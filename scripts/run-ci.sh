#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

# Keep these checks in sync with .github/workflows by hand.
if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    cat <<'EOF'
Usage: scripts/run-ci.sh [job ...]

Run all checks by default, or name one or more jobs. Stop at the first failed job.

  quality   Check workflows (if actionlint is installed), nightly rustfmt, Clippy and rustdoc
  msrv      Check the workspace on Rust 1.87.0
  wasm      Build the four default libraries for wasm32-unknown-unknown
  python    Rebuild the extension with maturin and run pytest
  test      Run workspace tests with all features using cargo-nextest
  doctest   Run Rust documentation examples with all features
  features  Check default dependencies and test default, nauty and mixed builds
  edn       Check standalone EDN feature combinations, lint and docs
  docs      Rebuild the extension, test examples and build the Zensical site

Jobs that build umol-py use Python 3.13 in umol-py/.venv.
The docs job also needs the docs dependency group from umol-py/pyproject.toml.
GitHub tests the packaged wheels and source distribution on its runners.
EOF
    exit 0
fi

if (( $# == 0 )); then
    set -- quality msrv wasm python test doctest features edn docs
fi

export CARGO_INCREMENTAL=0 INSTA_UPDATE=no
for job in "$@"; do
    printf '\n==> %s\n' "$job"
    (
        case "$job" in
            quality|msrv|test|doctest|python|docs)
                # shellcheck disable=SC1091
                source umol-py/.venv/bin/activate
                python -c 'import sys; sys.version_info[:2] == (3, 13) or sys.exit("Expected Python 3.13 in umol-py/.venv")'
                ;;
        esac

        case "$job" in
            quality)
                if command -v actionlint >/dev/null; then
                    actionlint .github/workflows/*.yml
                else
                    echo "Skipping workflow lint because actionlint is unavailable" >&2
                fi
                cargo +nightly fmt --all -- --check
                cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
                RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --all-features --no-deps
                ;;
            msrv)
                cargo +1.87.0 check --locked --workspace --all-targets --all-features
                ;;
            wasm)
                cargo build --locked --target wasm32-unknown-unknown --lib \
                    -p umol-graph-core -p umol-graph-ir -p umol-io -p umol-graph
                ;;
            python|docs)
                cd umol-py
                maturin develop --locked
                if [[ $job == python ]]; then
                    python -m pytest -q tests
                else
                    python -m pytest -q tests/test_import.py tests/test_docs.py
                    zensical build --clean
                fi
                ;;
            test)
                cargo nextest run --locked --workspace --all-features --tests --no-fail-fast
                ;;
            doctest)
                cargo test --locked --workspace --all-features --doc
                ;;
            features)
                export CARGO_PROFILE_TEST_DEBUG=0
                cargo tree --locked --color never --edges normal,build --prefix none \
                    -p umol-graph-core -p umol-graph-ir -p umol-io -p umol-graph |
                    awk '$1 == "umol-nauty-sys" || $1 == "cc" { print "Unexpected default dependency", $0; failed = 1 }
                         END { exit failed }'
                cargo test --locked --quiet --tests -p umol-graph-core --features proptest
                cargo test --locked --quiet --tests --examples -p umol-graph-ir --features proptest
                cargo test --locked --quiet --tests -p umol-io --features proptest,conformance
                cargo test --locked --quiet --tests -p umol-graph --features proptest,conformance
                cargo test --locked --quiet --tests -p umol-graph-core --features nauty
                cargo test --locked --quiet --tests --examples -p umol-graph-ir --features nauty
                cargo test --locked --quiet --tests -p umol-graph --features nauty
                cargo test --locked -p umol-graph-core --features nauty,proptest --test property automorphism
                cargo test --locked -p umol-graph-ir --features umol-graph-core/nauty \
                    --lib test_prepared_substructure_host_symmetry_cache
                ;;
            edn)
                cargo +1.87.0 check --locked -p umol-edn --lib
                cargo run --manifest-path umol-edn/tests/renamed/Cargo.toml
                cargo test --locked --tests -p umol-edn
                for features in macros,indexmap serde jiff uuid serde,jiff serde,uuid bignum serde,bignum; do
                    cargo test --locked --tests -p umol-edn --features "$features"
                done
                cargo test --locked --tests -p umol-edn -p umol-edn-macros --all-features
                cargo clippy --locked -p umol-edn -p umol-edn-macros --all-targets -- -D warnings
                cargo clippy --locked -p umol-edn -p umol-edn-macros --all-targets --all-features -- -D warnings
                export RUSTDOCFLAGS="-D warnings -D missing_docs"
                cargo doc --locked -p umol-edn -p umol-edn-macros --no-deps
                cargo doc --locked -p umol-edn -p umol-edn-macros --no-deps --features serde
                cargo doc --locked -p umol-edn -p umol-edn-macros --no-deps --features bignum
                cargo doc --locked -p umol-edn -p umol-edn-macros --no-deps --all-features
                ;;
            *)
                echo "Unknown job '$job'. Run scripts/run-ci.sh --help for the list." >&2
                exit 2
                ;;
        esac
    )
done
