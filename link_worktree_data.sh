#!/usr/bin/env bash
# Share the main tree's (gitignored) raw DepMap data and generated outputs with
# this git worktree.
#
# Thin wrapper around `manage.py link_worktree_data` (the single source of
# truth for the linking logic). data/* and outputs/* are gitignored, so a fresh
# `git worktree` starts with an empty data/raw/ (no DepMap files) and no per-app
# outputs/ artifacts.
#
# Run it from inside a worktree (or anywhere in the tree):
#     bash link_worktree_data.sh
#     ./manage.py link_worktree_data      # equivalent
#
# Raw data is read-shared; per-app outputs/figures/ and outputs/tables/ dirs are
# write-shared (a worktree run's figures/tables land in the main tree). Tracked
# scaffolding (figure_manifest.yaml, .gitkeep) and data/interim + data/processed
# stay per-worktree. Safe to re-run; refuses to run in the main tree.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
exec python3 "$here/manage.py" link_worktree_data "$@"
