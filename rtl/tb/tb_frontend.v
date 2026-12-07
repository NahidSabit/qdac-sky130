// Exhaustive self-checking test of dac_frontend: for all 256 codes the
// re-timed switch drives must reproduce the code as a weighted current sum,
// use a valid thermometer pattern, and keep true/complement drives disjoint.
`timescale 1ns/1ps
module tb_frontend;
    reg clk = 0, rst_n = 0;
    reg  [7:0]  code = 0;
    wire [3:0]  bp, bn;
    wire [14:0] up, un;
    integer c, k, ones, weight, errors = 0;

    dac_frontend dut (.clk(clk), .rst_n(rst_n), .code(code),
        .sw_bin_p(bp), .sw_bin_n(bn), .sw_una_p(up), .sw_una_n(un));

    always #0.5 clk = ~clk;   // 1 GHz

    initial begin
        #2.2 rst_n = 1;
        for (c = 0; c < 256; c = c + 1) begin
            @(negedge clk) code = c;
            @(posedge clk) #0.1;
            ones = 0;
            for (k = 0; k < 15; k = k + 1) ones = ones + up[k];
            weight = 16 * ones + bp;
            if (weight !== c) begin
                errors = errors + 1;
                $display("FAIL code %0d: weighted sum %0d", c, weight);
            end
            if ((up & un) !== 15'd0 || (up | un) !== 15'h7fff ||
                (bp & bn) !== 4'd0  || (bp | bn) !== 4'hf) begin
                errors = errors + 1;
                $display("FAIL code %0d: drives not complementary", c);
            end
            if (up !== ((15'h7fff >> (15 - ones)) & 15'h7fff) && ones != 0) begin
                errors = errors + 1;
                $display("FAIL code %0d: not a thermometer pattern", c);
            end
        end
        if (errors == 0) $display("PASS tb_frontend: 256/256 codes");
        else             $display("FAILED tb_frontend: %0d errors", errors);
        $finish;
    end
endmodule
