# RTL simulation (Icarus Verilog) and generic synthesis (Yosys)
SRC = bin2therm.v dac_frontend.v pulse_sequencer.v qctrl_top.v
PY ?= python3

.PHONY: all sim-frontend sim-qctrl vectors synth clean
all: sim-frontend sim-qctrl synth

sim:
	mkdir -p sim

vectors: | sim
	cd .. && $(PY) -c "from qdac import rtl_ref; rtl_ref.write_vectors('rtl/sim')"

sim-frontend: | sim
	iverilog -g2005 -Wall -o sim/tb_frontend.vvp bin2therm.v dac_frontend.v tb/tb_frontend.v
	vvp -n sim/tb_frontend.vvp

sim-qctrl: vectors
	iverilog -g2005 -Wall -o sim/tb_qctrl.vvp $(SRC) tb/tb_qctrl.v
	vvp -n sim/tb_qctrl.vvp

synth: | sim
	yosys -q synth.ys
	@grep -E "Number of cells|DFF" sim/synth_stat.txt

clean:
	rm -rf sim
