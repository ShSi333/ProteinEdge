// Tiny Tapeout style wrapper for ta_wnn.
// ui_in[7:0]  : feature byte
// uio_in[0]   : byte strobe (rising edge)      uio_in[2:1] : label (0 H, 1 E, 2 C)
// uio_in[3]   : train on this residue           uio_in[4]   : re-initialise TAs and LFSRs
// uo_out[1:0] : predicted class   uo_out[2] : valid pulse   uo_out[3] : busy   uo_out[4] : update applied
`default_nettype none
module tt_um_ShSi333_ta_wnn (
    input  wire [7:0] ui_in,
    output wire [7:0] uo_out,
    input  wire [7:0] uio_in,
    output wire [7:0] uio_out,
    output wire [7:0] uio_oe,
    input  wire       ena,
    input  wire       clk,
    input  wire       rst_n
);
    wire [1:0] cls; wire v, u, b;
    ta_wnn_top core (.clk(clk), .rst_n(rst_n), .din(ui_in), .strobe(uio_in[0]), .label(uio_in[2:1]),
                     .lvalid(uio_in[3]), .init(uio_in[4]), .cls(cls), .out_valid(v), .updated(u), .busy(b));
    assign uo_out  = {3'b000, u, b, v, cls};
    assign uio_out = 8'h00;
    assign uio_oe  = 8'h00;
    wire _unused = &{ena, uio_in[7:5], 1'b0};
endmodule
