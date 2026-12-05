#!/usr/bin/env bash

cd -- "$(dirname -- "$0")" || exit 1
shopt -s nullglob

for config in configs/*.toml; do
    echo "Rendering $config"
    tools/.venv/bin/python tools/animation/animation.py "$config" || exit 1
done
