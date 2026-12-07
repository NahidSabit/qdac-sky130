`timescale 1ns/1ps
// Waveform-memory pulse sequencer for one DAC channel.
//
// A host writes signed 8-bit envelope samples into a 64-entry memory. On
// `trigger`, the sequencer plays `length` samples, one per clock, scales them
// by an 8-bit unsigned `gain` (Q1.7, 128 = 1.0) and converts them to the
// offset-binary code the DAC expects (128 = zero output). Outside a pulse
// the output rests at mid-scale. `busy` is high while playing.
module pulse_sequencer #(
    parameter integer AW = 6
) (
    input  wire              clk,
    input  wire              rst_n,
    // memory write port
    input  wire              we,
    input  wire [AW-1:0]     waddr,
    input  wire signed [7:0] wdata,
    // playback control
    input  wire              trigger,
    input  wire [AW:0]       length,
    input  wire [7:0]        gain,
    output reg  [7:0]        code,
    output reg               busy
);
    reg signed [7:0] mem [0:(1<<AW)-1];
    reg [AW:0]       idx;

    always @(posedge clk) begin
        if (we) mem[waddr] <= wdata;
    end

    // signed sample x unsigned Q1.7 gain, rounded, saturated to [-128, 127]
    wire signed [7:0]  sample = mem[idx[AW-1:0]];
    wire signed [16:0] prod   = sample * $signed({1'b0, gain});
    wire signed [16:0] rnd    = (prod + 17'sd64) >>> 7;
    wire signed [7:0]  sat    = (rnd > 17'sd127)  ? 8'sd127 :
                                (rnd < -17'sd128) ? -8'sd128 : rnd[7:0];

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            idx  <= 0;
            busy <= 1'b0;
            code <= 8'd128;
        end else if (!busy) begin
            code <= 8'd128;
            if (trigger && length != 0) begin
                busy <= 1'b1;
                idx  <= 0;
            end
        end else begin
            code <= {~sat[7], sat[6:0]};   // two's complement -> offset binary
            if (idx == length - 1) begin
                busy <= 1'b0;
                idx  <= 0;
            end else begin
                idx <= idx + 1'b1;
            end
        end
    end
endmodule
