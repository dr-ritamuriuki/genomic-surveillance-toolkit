.PHONY: install test lint figures demo clean

install:
	python -m pip install -e ".[dev]"

test:
	python -m pytest -q

lint:
	ruff check gstk tests scripts

figures:
	python scripts/make_figures.py

demo:
	python scripts/simulate_batch.py -o data
	python -c "import sys;sys.path.insert(0,'scripts');from pathlib import Path;\
from scripts_demo import run" 2>/dev/null || python scripts/make_figures.py

clean:
	rm -rf data results.json .pytest_cache
