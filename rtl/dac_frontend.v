`timescale 1ns/1ps
// Digital front-end of the 8-bit segmented current-steering DAC.
//
// Splits the code into 4 binary LSBs and 4 MSBs, decodes the MSBs to a
// 15-bit thermometer word, and re-times every switch drive (true and
// complement) in a single register stage, so all current cells switch on the
// same clock edge. Equalising the decoder delay this way is what keeps the
// glitch energy of major-carry transitions (e.g. 127 -> 128) low.
//
// unary_seq selects the physical cell that implements thermometer bit j; it
// lets the layout use a switching sequence that cancels gradient errors
// (see qdac/layout.py). Default is the identity mapping.
module dac_frontend #(
    parameter integer NBITS = 8,
    parameter integer NLSB  = 4,
    parameter [((1<<(NBITS-NLSB))-1)*4-1:0] UNARY_SEQ = {
        4'd14, 4'd13, 4'd12, 4'd11, 4'd10, 4'd9, 4'd8,
        4'd7,  4'd6,  4'd5,  4'd4,  4'd3,  4'd2, 4'd1, 4'd0}
) (
    input  wire                              clk,
    input  wire                              rst_n,
    input  wire [NBITS-1:0]                  code,
    output reg  [NLSB-1:0]                   sw_bin_p,
    output reg  [NLSB-1:0]                   sw_bin_n,
    output reg  [(1<<(NBITS-NLSB))-2:0]      sw_una_p,
    output reg  [(1<<(NBITS-NLSB))-2:0]      sw_una_n
);
    localparam integer NMSB = NBITS - NLSB;
    localparam integer NUN  = (1 << NMSB) - 1;

    wire [NUN-1:0] therm;
    reg  [NUN-1:0] therm_phys;
    integer j;

    bin2therm #(.NB(NMSB)) u_dec (.bin(code[NBITS-1:NLSB]), .therm(therm));

    // route thermometer bit j to physical unary cell UNARY_SEQ[j]
    always @(*) begin
        therm_phys = {NUN{1'b0}};
        for (j = 0; j < NUN; j = j + 1)
            therm_phys[UNARY_SEQ[j*4 +: 4]] = therm[j];
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            // mid-scale-ish reset: all current steered to the negative output
            sw_bin_p <= {NLSB{1'b0}};
            sw_bin_n <= {NLSB{1'b1}};
            sw_una_p <= {NUN{1'b0}};
            sw_una_n <= {NUN{1'b1}};
        end else begin
            sw_bin_p <= code[NLSB-1:0];
            sw_bin_n <= ~code[NLSB-1:0];
            sw_una_p <= therm_phys;
            sw_una_n <= ~therm_phys;
        end
    end
endmodule
