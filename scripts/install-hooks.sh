#!/usr/bin/env bash

###############################################################################
# Installs git hooks from scripts/hooks/ as symlinks in .git/hooks/
###############################################################################

set -euo pipefail

# Verify we're at the repo root
if [ ! -d "scripts/hooks" ]; then
    echo "ERROR: Must be run from the primer3-rs repository root." >&2
    exit 1
fi

hooks_dir=".git/hooks"
mkdir -p "$hooks_dir"

for hook in scripts/hooks/*; do
    name=$(basename "$hook")
    target="$hooks_dir/$name"

    # Back up existing non-symlink hooks
    if [ -e "$target" ] && [ ! -L "$target" ]; then
        echo "Backing up existing $name hook to $target.bak"
        mv "$target" "$target.bak"
    fi

    # Create symlink (relative path from .git/hooks/ to scripts/hooks/)
    ln -sf "../../$hook" "$target"
    chmod +x "$hook"
    echo "Installed $name hook"
done

echo ""
echo "Git hooks installed successfully."
echo "Run 'PRIMER3_PRECOMMIT_TEST=1 git commit' to also run tests in pre-commit."
