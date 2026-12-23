.PHONY: all data combination regimes test
all: combination regimes test
data:
	python src/data.py
combination:
	python src/run_combination.py
regimes:
	python src/run_regimes.py
test:
	python -m pytest -q tests
