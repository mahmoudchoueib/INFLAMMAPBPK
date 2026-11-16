# Every target delegates to tasks.py so that `make <target>` and
# `python tasks.py <target>` behave identically on Linux, macOS and Windows.
.NOTPARALLEL:
PYTHON ?= $(firstword $(wildcard .venv/Scripts/python.exe .venv/bin/python) python)
TASKS = install lint test check data baseline whole analysis examples figures report \
        platform asuc reproduce dashboard dashboard-smoke audit-dashboard
.PHONY: $(TASKS)
$(TASKS):
	$(PYTHON) tasks.py $@
