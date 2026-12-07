.PHONY: setup pdk test results rtl clean
PY ?= python3

setup:
	$(PY) -m pip install -r requirements.txt

pdk:
	./scripts/fetch_pdk.sh

test:
	$(PY) -m pytest -q

results:
	$(PY) scripts/run_all.py

rtl:
	$(MAKE) -C rtl all

clean:
	rm -rf build rtl/sim .pytest_cache
