.PHONY: default
default: help

.PHONY: help
help:
	@echo "Usage: make <target>"
	@echo ""
	@echo "Targets:"
	@echo "  format        Sort imports and format code with ruff"
	@echo "  ruff          Check linting and formatting with ruff"
	@echo "  mypy          Run mypy"
	@echo "  lint          Run all linting"
	@echo "  test          Run tests (excluding slow)"
	@echo "  test-all      Run all tests"
	@echo "  docs          Build the Sphinx HTML documentation"

.PHONY: format
format:
	uv run ruff check --fix .
	uv run ruff format .

.PHONY: ruff
ruff:
	uv run ruff check .
	uv run ruff format --check .

.PHONY: mypy
mypy:
	uv run mypy chew tests

.PHONY: lint
lint: ruff mypy

.PHONY: test
test:
	uv run pytest . -m "not slow"

.PHONY: test-all
test-all:
	uv run pytest .

.PHONY: docs
docs:
	uv run $(MAKE) -C docs html
