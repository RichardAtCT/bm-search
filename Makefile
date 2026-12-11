# make all FIELD=dev   -> full pipeline on one field (default dev)
# make demo            -> whole pipeline offline on synthetic data
PY ?= .venv/bin/python
FIELD ?= dev
export BM_DATA ?= data
export BM_OUT ?= out
export BM_FIELDS ?= config/fields.yaml

.PHONY: all venv query crossmatch untimely select truth vet report inject test demo propose-fields freeze-hashes

all: query crossmatch untimely select truth vet report

venv:
	python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

query:
	$(PY) src/query_catwise.py --field $(FIELD)
crossmatch:
	$(PY) src/crossmatch_gaia.py --field $(FIELD)
untimely:
	$(PY) src/untimely_pm.py --field $(FIELD)
select:
	$(PY) src/select_candidates.py --field $(FIELD)
truth:
	$(PY) src/truth.py --field $(FIELD)
vet:
	$(PY) src/vet.py --field $(FIELD) $(VETFLAGS)
report:
	$(PY) src/report.py --field $(FIELD)
inject:
	$(PY) src/inject.py --field $(FIELD)
propose-fields:
	$(PY) src/propose_fields.py

# lines to paste into prereg/thresholds.md when freezing
freeze-hashes:
	@$(PY) -c "import hashlib, os; fs = ['config/pipeline.yaml', 'config/fields.yaml'] + ([os.environ['BM_FIELDS']] if os.environ.get('BM_FIELDS', 'config/fields.yaml') != 'config/fields.yaml' else []); [print(f, 'sha256:', hashlib.sha256(open(f, 'rb').read()).hexdigest()) for f in fs]"

test:
	$(PY) -m pytest -q tests

demo:
	rm -rf ./demo
	$(PY) src/synth.py --out demo
	$(MAKE) all inject BM_DATA=demo/data BM_OUT=demo/out BM_FIELDS=demo/fields.yaml VETFLAGS=--offline BM_OFFLINE=1 FIELD=dev
