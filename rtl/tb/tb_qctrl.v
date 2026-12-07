// Self-checking test of the I/Q controller. Envelope samples and the
// expected DAC codes come from the Python reference model
// (qdac/rtl_ref.py writes sim/*.hex). The test loads both channels, fires a
// pulse, rebuilds each DAC code from its switch drives and compares it with
// the reference, cycle by cycle.
`timescale 1ns/1ps
module tb_qctrl;
    localparam LEN = 40;
    reg clk = 0, rst_n = 0, we_i = 0, we_q = 0, trigger = 0;
    reg [5:0] waddr = 0;
    reg [7:0] wdata = 0;
    reg [7:0] gain;
    wire busy;
    wire [3:0]  ibp, ibn, qbp, qbn;
    wire [14:0] iup, iun, qup, qun;

    reg [7:0] smp_i [0:LEN-1];
    reg [7:0] smp_q [0:LEN-1];
    reg [7:0] exp_i [0:LEN-1];
    reg [7:0] exp_q [0:LEN-1];
    reg [7:0] gain_mem [0:0];
    integer n, k, ci, cq, errors = 0, checked = 0;

    qctrl_top dut (.clk(clk), .rst_n(rst_n), .we_i(we_i), .we_q(we_q),
        .waddr(waddr), .wdata(wdata), .trigger(trigger), .length(LEN[6:0]),
        .gain(gain), .busy(busy),
        .i_bin_p(ibp), .i_bin_n(ibn), .i_una_p(iup), .i_una_n(iun),
        .q_bin_p(qbp), .q_bin_n(qbn), .q_una_p(qup), .q_una_n(qun));

    always #0.25 clk = ~clk;  // 2 GS/s

    function integer decode(input [3:0] b, input [14:0] u);
        integer m, s;
        begin
            s = 0;
            for (m = 0; m < 15; m = m + 1) s = s + u[m];
            decode = 16 * s + b;
        end
    endfunction

    initial begin
        $readmemh("sim/samples_i.hex", smp_i);
        $readmemh("sim/samples_q.hex", smp_q);
        $readmemh("sim/expected_i.hex", exp_i);
        $readmemh("sim/expected_q.hex", exp_q);
        $readmemh("sim/gain.hex", gain_mem);
        gain = gain_mem[0];
        $dumpfile("sim/tb_qctrl.vcd");
        $dumpvars(0, tb_qctrl);
        #1.1 rst_n = 1;
        // load waveform memories
        for (n = 0; n < LEN; n = n + 1) begin
            @(negedge clk) begin we_i = 1; waddr = n; wdata = smp_i[n]; end
            @(negedge clk) begin we_i = 0; we_q = 1; wdata = smp_q[n]; end
            @(negedge clk) we_q = 0;
        end
        // idle outputs must sit at mid-scale
        @(posedge clk) #0.05;
        if (decode(ibp, iup) != 128 || decode(qbp, qup) != 128) begin
            errors = errors + 1; $display("FAIL: idle output not mid-scale");
        end
        @(negedge clk) trigger = 1;
        @(negedge clk) trigger = 0;
        // two register stages (sequencer, front-end) before the first sample
        @(posedge clk);
        for (n = 0; n < LEN; n = n + 1) begin
            @(posedge clk) #0.05;
            ci = decode(ibp, iup); cq = decode(qbp, qup);
            checked = checked + 1;
            if (ci != exp_i[n] || cq != exp_q[n]) begin
                errors = errors + 1;
                $display("FAIL sample %0d: I %0d (exp %0d)  Q %0d (exp %0d)",
                         n, ci, exp_i[n], cq, exp_q[n]);
            end
        end
        repeat (3) @(posedge clk);
        #0.05;
        if (busy || decode(ibp, iup) != 128) begin
            errors = errors + 1; $display("FAIL: did not return to idle");
        end
        if (errors == 0) $display("PASS tb_qctrl: %0d/%0d samples on both channels", checked, LEN);
        else             $display("FAILED tb_qctrl: %0d errors", errors);
        $finish;
    end
endmodule
