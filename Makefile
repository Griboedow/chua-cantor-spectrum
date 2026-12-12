PYTHON ?= python
.PHONY: test audit figure paper check
test:
	$(PYTHON) -m unittest discover -s tests -v

audit:
	$(PYTHON) -m src.audit

figure:
	$(PYTHON) -m scripts.figures

paper: figure
	cd paper && tectonic --keep-logs chua-cantor-spectrum.tex

check: test
	$(PYTHON) -m src.audit | diff -u data/example3.csv -
