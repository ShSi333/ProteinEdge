// hyb_wnn: Option 2. A frozen hardwired LUT bank (K1 LUTs, trained off-chip) plus a small on-chip-trainable
// Tsetlin-Automaton bank (K LUTs). Class score = hardwired votes + WGT * trainable votes. The margin rule
// (on the combined score) trains only the TA bank. Otherwise identical to ta_wnn.
//
// Input : one residue = 24 feature bits (8 profile-weighted chemistry properties x 3 thermometer bits),
//         sent as 3 bytes (bits 7:0, then 15:8, then 23:16). The label (and label-valid) are sampled
//         with the third byte and refer to the residue at the window centre after that shift,
//         i.e. W/2 residues back. Send W/2 all-zero residues after each chain.
// Model : K LUTs with NIN=4 inputs, class-major (LUTs 0..G-1 vote H, G..2G-1 vote E, 2G..3G-1 vote C).
//         Each LUT entry is a saturating counter (Tsetlin Automaton) with 2^SB states; it votes 1 when
//         its MSB is set. Wiring is fixed and given by CONN (from the software generator).
// Train : when label-valid is set and margin m = s_true - s_bestrival < T, each addressed TA of the true
//         class is incremented and each addressed TA of the strongest rival is decremented, each with
//         probability (T-m)/2T, using an 8-bit slice of a per-class 32-bit Galois LFSR.
// Bit-exact with tapcore.py (software reference).
// v4: two-stage vote count. EVAL1 registers 4 partial counts of the frozen votes per class plus the trainable
//     count; EVAL2 adds them into s0/s1/s2. One extra cycle per residue; scores and outputs are unchanged.
module hyb_wnn #(
    parameter K1  = 600,            // hardwired LUTs
    parameter WGT = 1,              // weight of each trainable vote
    parameter [K1*4*9-1:0] CONN1 = 0,  // hardwired wiring (IW1 = 9)
    parameter [K1*16-1:0]  TAB1  = 0,  // hardwired tables
    parameter W   = 3,              // residues in the window (odd)
    parameter FB  = 24,             // feature bits per residue
    parameter K   = 600,            // LUTs (multiple of 3)
    parameter NIN = 4,              // LUT inputs (address bits); table size 16
    parameter SB  = 8,              // TA state bits (2^SB states)
    parameter T   = 64,             // margin threshold, power of two, <= 128
    parameter IW  = 7,              // bits per wiring index, >= clog2(W*FB)
    parameter [K*NIN*IW-1:0] CONN = 0
)(
    input            clk,
    input            rst_n,
    input      [7:0] din,           // feature byte
    input            strobe,        // rising edge = take din
    input      [1:0] label,         // 0 helix, 1 strand, 2 coil
    input            lvalid,        // train on this step
    input            init,          // re-initialise all TAs and LFSRs
    output reg [1:0] cls,           // predicted class of the window centre
    output reg       out_valid,     // one-cycle pulse when cls is new
    output reg       updated,       // pulses with out_valid when a training update was applied
    output           busy
);
    localparam G  = K / 3;
    localparam NF = W * FB;
    localparam G1 = K1 / 3;
    localparam SW = $clog2(G1 + WGT * G + 1);
    localparam SWT = $clog2(G + 1);
    localparam TS = 1 << (SB - 1);  // N: first state that votes 1
    localparam TH = 128 / T;        // (T-m)/2T * 256 = (T-m) * 128/T
    localparam [31:0] POLY = 32'h80200003;
    localparam [31:0] SEED0 = 32'h0000ACE1, SEED1 = 32'h0000BEEF, SEED2 = 32'h00001234;
    localparam S_IDLE = 3'd0, S_EVAL = 3'd1, S_DEC = 3'd2, S_UPD = 3'd3;
    localparam Q  = G1 / 4;         // frozen votes per partial group (last group takes the remainder)
    localparam QL = G1 - 3 * Q;
    localparam PW = $clog2(QL + 1);

    function [31:0] lfsr_next(input [31:0] v);
        lfsr_next = v[0] ? ((v >> 1) ^ POLY) : (v >> 1);
    endfunction
    function [SWT-1:0] popcount(input [G-1:0] v);
        integer i;
        begin
            popcount = 0;
            for (i = 0; i < G; i = i + 1) popcount = popcount + {{(SWT-1){1'b0}}, v[i]};
        end
    endfunction
    function [PW-1:0] popq(input [QL-1:0] v);
        integer i;
        begin
            popq = 0;
            for (i = 0; i < QL; i = i + 1) popq = popq + {{(PW-1){1'b0}}, v[i]};
        end
    endfunction

    // ---------------- input assembly and window ----------------
    reg  [2:0]  st;
    reg  [1:0]  bc;                 // byte count 0..2
    reg  [15:0] lo;                 // first two bytes of the residue
    reg  [NF-1:0] win;              // column 0 = oldest residue, column W-1 = newest
    reg  [1:0]  lab;
    reg         lv;
    reg         strobe_d;
    localparam CWB = $clog2(W + 1);
    reg  [CWB-1:0] clr;             // after reset: shift W zero residues into the window (no reset on win)
    wire        take = strobe & ~strobe_d & (st == S_IDLE) & (clr == 0);
    wire        init_all = ~rst_n | init;
    assign busy = (st != S_IDLE) | (clr != 0);

    // ---------------- LUTs with TA storage ----------------
    reg  [31:0] l0, l1, l2;         // per-class LFSRs
    reg  [1:0]  yreg, rreg;
    reg  [8:0]  thr;
    wire [K-1:0] vote;

    genvar k;
    generate
        for (k = 0; k < K; k = k + 1) begin : lut
            localparam integer C = k / G;
            localparam integer J = k % G;
            localparam integer SH = (3 * J) % 25;
            localparam [1:0] C2 = (C == 0) ? 2'd0 : (C == 1) ? 2'd1 : 2'd2;
            localparam [SB-1:0] I0 = {1'b0, {(SB-1){1'b1}}}, I1 = {1'b1, {(SB-1){1'b0}}};
            wire [NIN*IW-1:0] cc = CONN[k*NIN*IW +: NIN*IW];
            wire [3:0] a = {win[cc[3*IW +: IW]], win[cc[2*IW +: IW]], win[cc[1*IW +: IW]], win[cc[0 +: IW]]};
            wire [16*SB-1:0] tav;                // 16 entries, each its own clock-gated register
            wire [SB-1:0] cur = tav[a*SB +: SB];
            assign vote[k] = cur[SB-1];
            wire [31:0] lc = (C == 0) ? l0 : (C == 1) ? l1 : l2;
            wire [7:0]  rb = lc[SH +: 8];
            wire        go = ({1'b0, rb} < thr);
            // clock-gated storage: one ICG per table entry; the entry is clocked only on init or when it is written
            wire inc = (yreg == C2) && (cur != {SB{1'b1}});
            wire dec = (rreg == C2) && (cur != {SB{1'b0}});
            wire wr  = (st == S_UPD) && go && (inc || dec);
            wire [SB-1:0] nxt = inc ? cur + 1'b1 : cur - 1'b1;
            genvar e;
            for (e = 0; e < 16; e = e + 1) begin : ent
                localparam [SB-1:0] IE = (((k + e) % 2) == 1) ? I1 : I0;
                wire gclk;
                icg u_icg (.clk(clk), .en(init_all | (wr && a == e)), .gclk(gclk));
                reg [SB-1:0] q;
                always @(posedge gclk) q <= init_all ? IE : nxt;
                assign tav[e*SB +: SB] = q;
            end
        end
    endgenerate

    // ---------------- hardwired bank ----------------
    wire [K1-1:0] hv;
    genvar h;
    generate
        for (h = 0; h < K1; h = h + 1) begin : hlut
            wire [4*9-1:0] cc = CONN1[h*36 +: 36];
            wire [3:0] a = {win[cc[27 +: 9]], win[cc[18 +: 9]], win[cc[9 +: 9]], win[cc[0 +: 9]]};
            localparam [15:0] TT = TAB1[h*16 +: 16];
            assign hv[h] = TT[a];
        end
    endgenerate

    // ---------------- scores, decision, control ----------------
    reg [12*PW-1:0] pp;              // stage-1 partial counts: class c, group g at (c*4+g)*PW
    reg [3*SWT-1:0] pt;              // stage-1 trainable-vote counts per class
    integer pc, pg;
    wire [SW-1:0] s0, s1, s2;   // v4.2: stage 2 is combinational, used directly in DEC (no EVAL2 cycle)
    function [SW-1:0] sum4(input [4*PW-1:0] v);
        sum4 = {{(SW-PW){1'b0}}, v[0 +: PW]} + {{(SW-PW){1'b0}}, v[PW +: PW]}
             + {{(SW-PW){1'b0}}, v[2*PW +: PW]} + {{(SW-PW){1'b0}}, v[3*PW +: PW]};
    endfunction
    assign s0 = sum4(pp[0*PW +: 4*PW]) + WGT * pt[0*SWT +: SWT];
    assign s1 = sum4(pp[4*PW +: 4*PW]) + WGT * pt[1*SWT +: SWT];
    assign s2 = sum4(pp[8*PW +: 4*PW]) + WGT * pt[2*SWT +: SWT];
    wire [1:0] pred = (s1 > s0 && s1 >= s2) ? 2'd1 : (s2 > s0 && s2 > s1) ? 2'd2 : 2'd0;
    wire [1:0] y = lab;
    wire [1:0] r = (y == 2'd0) ? ((s2 > s1) ? 2'd2 : 2'd1) :
                   (y == 2'd1) ? ((s2 > s0) ? 2'd2 : 2'd0) :
                                 ((s1 > s0) ? 2'd1 : 2'd0);
    wire [SW-1:0] sy = (y == 2'd0) ? s0 : (y == 2'd1) ? s1 : s2;
    wire [SW-1:0] sr = (r == 2'd0) ? s0 : (r == 2'd1) ? s1 : s2;
    wire signed [SW+1:0] m = $signed({2'b00, sy}) - $signed({2'b00, sr});
    wire upd = lv && (m < T);
    localparam signed [SW+1:0] TSG = T;
    localparam integer LTH = $clog2(TH);
    wire [SW+1:0] dm = TSG - m;                          // T - m, positive whenever upd
    wire [SW+9:0] tm = {8'b0, dm} << LTH;                // (T - m) * 128/T
    wire [8:0] thr_n = (tm > 256) ? 9'd256 : tm[8:0];

    // Window: plain enabled register on the main clock (v3.1). A gated window clock (one ICG driving 360 flops)
    // gave a deep clock subtree whose late arrival caused ff-corner hold violations on the lo -> win paths.
    wire wen = (st == S_IDLE) && (clr != 0 || (take && bc == 2));
    always @(posedge clk) if (wen) win <= {(clr != 0) ? {FB{1'b0}} : {din, lo}, win[NF-1:FB]};
    // Datapath registers: no reset. The window is cleared after reset by shifting in W zero residues
    // (busy stays high meanwhile), which keeps the reset net small and is bit-exact with a reset window.
    always @(posedge clk) begin
        if (st == S_IDLE && clr == 0 && take) begin
            if (bc == 2) begin lab <= label; lv <= lvalid; end
            else if (bc == 0) lo[7:0] <= din;
            else lo[15:8] <= din;
        end
        if (st == S_EVAL) begin        // stage 1: partial counts
            for (pc = 0; pc < 3; pc = pc + 1) begin
                for (pg = 0; pg < 4; pg = pg + 1)
                    pp[(pc*4+pg)*PW +: PW] <= popq((pg == 3) ? hv[pc*G1 + 3*Q +: QL]
                                                             : {{(QL-Q){1'b0}}, hv[pc*G1 + pg*Q +: Q]});
                pt[pc*SWT +: SWT] <= popcount(vote[pc*G +: G]);
            end
        end
        if (st == S_DEC && upd && !init) begin
            yreg <= y; rreg <= r; thr <= thr_n;
        end
    end

    // Control registers: reset.
    always @(posedge clk) begin
        out_valid <= 1'b0;
        updated   <= 1'b0;
        strobe_d  <= strobe;
        if (init_all) begin
            l0 <= SEED0; l1 <= SEED1; l2 <= SEED2;
        end
        if (~rst_n) begin
            st <= S_IDLE; bc <= 0; clr <= W[CWB-1:0]; cls <= 0; strobe_d <= 0;
        end else begin
            case (st)
                S_IDLE: begin
                    if (clr != 0) clr <= clr - 1'b1;
                    else if (take) begin
                        if (bc == 2) begin bc <= 0; st <= S_EVAL; end
                        else bc <= bc + 1'b1;
                    end
                end
                S_EVAL:  st <= S_DEC;
                S_DEC: begin
                    cls <= pred; out_valid <= 1'b1;
                    if (upd && !init) begin
                        updated <= 1'b1;
                        if (y == 2'd0 || r == 2'd0) l0 <= lfsr_next(l0);
                        if (y == 2'd1 || r == 2'd1) l1 <= lfsr_next(l1);
                        if (y == 2'd2 || r == 2'd2) l2 <= lfsr_next(l2);
                        st <= S_UPD;
                    end else st <= S_IDLE;
                end
                S_UPD: st <= S_IDLE;
                default: st <= S_IDLE;
            endcase
        end
    end
endmodule

// integrated clock gate: sky130 latch-based ICG in synthesis, behavioural model in RTL simulation
module icg (input clk, input en, output gclk);
`ifdef SYNTHESIS
    sky130_fd_sc_hd__dlclkp_1 u (.CLK(clk), .GATE(en), .GCLK(gclk));
`else
    reg en_l;
    /* verilator lint_off LATCH */
    always @(*) if (!clk) en_l = en;   // transparent-low latch, as in a real ICG
    /* verilator lint_on LATCH */
    assign gclk = clk & en_l;
`endif
endmodule
