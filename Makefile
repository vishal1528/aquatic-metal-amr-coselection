PYTHON ?= .venv/Scripts/python.exe
ifeq ($(wildcard $(PYTHON)),)
PYTHON := python3
endif

.PHONY: help test lint typecheck phase1 all paper clean

help:
	@echo "Targets: test | lint | typecheck | phase1 | all | paper | clean"

test:
	$(PYTHON) -m pytest -v --cov=src/amrlib --cov-report=term-missing

lint:
	$(PYTHON) -m ruff check src tests
	$(PYTHON) -m black --check src tests

typecheck:
	$(PYTHON) -m mypy src/amrlib src/01_fetch_plasmids.py

phase1:
	$(PYTHON) src/01_fetch_plasmids.py --config config/config.yaml

all:
	snakemake -c4 --printshellcmds

paper:
	$(PYTHON) src/06_build_report.py --config config/config.yaml
	cd paper && pdflatex -interaction=nonstopmode technical_note.tex && bibtex technical_note && pdflatex -interaction=nonstopmode technical_note.tex && pdflatex -interaction=nonstopmode technical_note.tex

clean:
	rm -rf .pytest_cache .mypy_cache .ruff_cache htmlcov .coverage
