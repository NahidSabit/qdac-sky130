`timescale 1ns/1ps
// Two-channel (I/Q) qubit-drive controller: pulse sequencers feeding the
// switch-driver front-ends of two 8-bit current-steering DACs.
module qctrl_top (
    input  wire        clk,
    input  wire        rst_n,
    input  wire        we_i,
    input  wire        we_q,
    input  wire [5:0]  waddr,
    input  wire [7:0]  wdata,
    input  wire        trigger,
    input  wire [6:0]  length,
    input  wire [7:0]  gain,
    output wire        busy,
    output wire [3:0]  i_bin_p, i_bin_n,
    output wire [14:0] i_una_p, i_una_n,
    output wire [3:0]  q_bin_p, q_bin_n,
    output wire [14:0] q_una_p, q_una_n
);
    wire [7:0] code_i, code_q;
    wire       busy_q;

    pulse_sequencer u_seq_i (.clk(clk), .rst_n(rst_n), .we(we_i), .waddr(waddr),
        .wdata(wdata), .trigger(trigger), .length(length), .gain(gain),
        .code(code_i), .busy(busy));
    pulse_sequencer u_seq_q (.clk(clk), .rst_n(rst_n), .we(we_q), .waddr(waddr),
        .wdata(wdata), .trigger(trigger), .length(length), .gain(gain),
        .code(code_q), .busy(busy_q));

    dac_frontend u_fe_i (.clk(clk), .rst_n(rst_n), .code(code_i),
        .sw_bin_p(i_bin_p), .sw_bin_n(i_bin_n), .sw_una_p(i_una_p), .sw_una_n(i_una_n));
    dac_frontend u_fe_q (.clk(clk), .rst_n(rst_n), .code(code_q),
        .sw_bin_p(q_bin_p), .sw_bin_n(q_bin_n), .sw_una_p(q_una_p), .sw_una_n(q_una_n));
endmodule
