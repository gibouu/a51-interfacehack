# No dependencies. Python 3.9+, standard library only.
DATA ?= $(HOME)/Downloads/data_set/interactions.csv
PY   ?= python3 -I

.PHONY: all transfer audit ceiling benchmark unified verify clean
all: audit ceiling transfer benchmark unified

transfer:  ## the headline: cross-protein transfer, deterministic
	$(PY) bin/transfer.py $(DATA) | tee results/transfer.txt
audit:     ## shape of the data, every provider figure re-derived
	$(PY) bin/audit.py $(DATA) | tee results/audit.txt
ceiling:   ## what the measurement can actually support
	$(PY) bin/ceiling_context.py | tee results/ceiling.txt
benchmark: ## all methods, all four tasks, one harness
	$(PY) bin/benchmark.py $(DATA) | tee results/benchmark.txt
unified:   ## matched C3 ladder, shifted-region control, MFE vs confidence, indel boundary
	$(PY) bin/unified_benchmark.py $(DATA) | tee results/unified_benchmark.log
verify:    ## recompute every number quoted in the README and fail on drift
	$(PY) bin/verify.py $(DATA)
clean:
	rm -f results/*.txt

crossassay: ## the one condition-matched outside source, and why it fails
	$(PY) bin/crossassay.py | tee results/crossassay.txt

benchmark-exact: ## the whole benchmark with no sampling anywhere
	$(PY) bin/benchmark_exact.py $(DATA) | tee results/benchmark_exact.txt

pretrained: ## the pretrained arm. RUN ON AWS, needs torch
	$(PY) bin/pretrained.py $(DATA) | tee results/pretrained.txt
capacity: ## does capacity alone fix transfer? stdlib only
	$(PY) bin/capacity.py $(DATA) | tee results/capacity.txt
