.PHONY: test check hooks

test:
	python -m pytest -q

# Fails if any tracked or staged file looks like person-level data.
check:
	python tools/check_no_person_data.py --all

hooks:
	git config core.hooksPath .githooks
