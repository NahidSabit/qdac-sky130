`timescale 1ns/1ps
// Binary-to-thermometer decoder for the unary MSB segment.
// t[j] = 1 when bin > j, so code n turns on exactly n unary cells.
module bin2therm #(
    parameter integer NB = 4
) (
    input  wire [NB-1:0]       bin,
    output wire [(1<<NB)-2:0]  therm
);
    genvar j;
    generate
        for (j = 0; j < (1 << NB) - 1; j = j + 1) begin : g_therm
            assign therm[j] = (bin > j);
        end
    endgenerate
endmodule
