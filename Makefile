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
	$(PYTHON) -m mypy src

phase1:
	$(PYTHON) src/01_fetch_plasmids.py --config config/config.yaml

all:
	snakemake -c4 --printshellcmds

paper:
	$(PYTHON) src/06_build_report.py --config config/config.yaml
	$(PYTHON) src/07_build_paper.py --config config/config.yaml

clean:
	rm -rf .pytest_cache .mypy_cache .ruff_cache htmlcov .coverage
