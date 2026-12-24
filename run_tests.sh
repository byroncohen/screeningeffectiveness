#!/bin/bash
# usage: ./run_tests.sh [filter]
cd "$(dirname "$0")"
if [ -n "$1" ]; then Rscript -e "res <- testthat::test_dir('tests/testthat', filter='$1', reporter='summary', stop_on_failure=TRUE)"
else Rscript -e "res <- testthat::test_dir('tests/testthat', reporter='summary', stop_on_failure=TRUE)"; fi
