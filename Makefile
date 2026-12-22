.DEFAULT_GOAL := help

.PHONY: help setup download build fmt lint test check coverage docs bench clean

help: ## Show available targets
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-10s\033[0m %s\n", $$1, $$2}'

setup: ## Install Python dev/docs deps and git pre-commit/pre-push hooks
	uv sync --all-groups
	pre-commit install --hook-type pre-commit --hook-type pre-push

download: ## Download large test fixtures and public INSDC/GenBank/EMBL specification texts
	./scripts/fetch_fixtures.sh
	./scripts/fetch_specs.sh

build: ## Build release Rust binaries and editable Python extension
	cargo build --release -p gbars-core -p gbars-cli
	uv run maturin develop --release

fmt: ## Format Rust and Python sources
	cargo fmt --all
	uv run ruff format python/ tests/python/ scripts/

lint: ## Run format checks, clippy, ruff, and mypy
	cargo fmt --all -- --check
	uv run ruff format --check python/ tests/python/ scripts/
	cargo clippy --workspace --all-targets -- -D warnings
	uv run ruff check python/ tests/python/ scripts/
	uv run mypy python/ tests/python/

test: ## Run all Rust and Python tests
	cargo test --workspace --release
	uv run pytest -v

check: lint test ## Run linters, tests, and cargo-deny audit
	cargo deny --offline check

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

bench: ## Run compression and random-access benchmarks
	uv run python scripts/benchmark.py

clean: ## Remove build, coverage, and docs artifacts
	rm -rf target dist site coverage .pytest_cache .mypy_cache .ruff_cache .coverage
