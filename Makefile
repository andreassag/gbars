.DEFAULT_GOAL := help

.PHONY: help setup hooks fixtures specs build wheel test test-rust test-py fmt fmt-check lint audit check coverage docs docs-serve bench clean

help: ## Show available targets
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-14s\033[0m %s\n", $$1, $$2}'

setup: ## Install Python dev/docs deps and git pre-commit/pre-push hooks
	uv sync --all-groups
	pre-commit install --hook-type pre-commit --hook-type pre-push

hooks: ## Install git pre-commit and pre-push hooks
	pre-commit install --hook-type pre-commit --hook-type pre-push

fixtures: ## Download large real-world GenBank/EMBL test fixtures
	./scripts/fetch_fixtures.sh

specs: ## Download public INSDC/GenBank/EMBL specification texts
	./scripts/fetch_specs.sh

build: ## Build release Rust binaries and editable Python extension
	cargo build --release -p gbars-core -p gbars-cli
	uv run maturin develop --release

wheel: ## Build distributable abi3 Python wheel in dist/
	uv run maturin build --release --out dist

test-rust: ## Run all Rust unit, property, and CLI integration tests
	cargo test --workspace --release

test-py: ## Run Python pytest suite
	uv run pytest -v

test: test-rust test-py ## Run all Rust and Python tests

fmt: ## Format Rust and Python sources
	cargo fmt --all
	uv run ruff format python/ tests/python/ scripts/

fmt-check: ## Check Rust and Python formatting
	cargo fmt --all -- --check
	uv run ruff format --check python/ tests/python/ scripts/

lint: fmt-check ## Run format checks, clippy, ruff, and mypy
	cargo clippy --workspace --all-targets -- -D warnings
	uv run ruff check python/ tests/python/ scripts/
	uv run mypy python/ tests/python/

audit: ## Run cargo-deny supply-chain and license audit
	cargo deny --offline check

check: lint test ## Run all linters, type checks, and tests

coverage: ## Generate Rust (LCOV + HTML) and Python (XML + HTML) coverage reports
	mkdir -p coverage
	cargo llvm-cov --workspace --exclude gbars-py --lcov --output-path coverage/rust.lcov
	cargo llvm-cov report --html --output-dir coverage/rust-html
	uv run pytest --cov=gbars --cov-report=term-missing --cov-report=xml:coverage/python.xml --cov-report=html:coverage/python-html

docs: ## Build MkDocs Material site + rustdoc under site/rust/
	uv run --group docs mkdocs build --strict
	cargo doc --workspace --exclude gbars-py --no-deps
	rm -rf site/rust
	cp -r target/doc site/rust

docs-serve: ## Serve MkDocs documentation locally with live reload
	uv run --group docs mkdocs serve

bench: ## Run compression and random-access benchmarks
	uv run python scripts/benchmark.py

clean: ## Remove build, coverage, and docs artifacts
	rm -rf target dist site coverage .pytest_cache .mypy_cache .ruff_cache .coverage
