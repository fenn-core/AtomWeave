#!/usr/bin/env bash

for config in configs/*.toml; do
    echo "Running $config"
    ./build/release/AtomWeave "$config"
done
