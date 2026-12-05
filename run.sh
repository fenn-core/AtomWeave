#!/usr/bin/env bash

cd -- "$(dirname -- "$0")" || exit 1
shopt -s nullglob

for config in configs/*.toml; do
    echo "Running $config"
    ./build/release/AtomWeave "$config" || echo "Simulation failed: $config" >&2
done
