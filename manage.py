#!/usr/bin/env python3
"""
manage.py - Global CLI for the AML Mitochondrial Proteome Project

Usage:
  python manage.py startapp <app_name>
  python manage.py add_dataset <dataset_name>
"""
import argparse
import subprocess
from pathlib import Path
from textwrap import dedent

PROJECT_ROOT = Path(__file__).resolve().parent
CONFIG_PATH = PROJECT_ROOT / "config" / "global_settings.yaml"


def create_dirs(paths):
    for p in paths:
        path = PROJECT_ROOT / p
        path.mkdir(parents=True, exist_ok=True)
        print(f"Created directory: {path.relative_to(PROJECT_ROOT)}")


def create_file_if_missing(relative_path, content):
    path = PROJECT_ROOT / relative_path
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
        print(f"Created file: {path.relative_to(PROJECT_ROOT)}")


def startapp(args):
    app_name = args.app_name
    print(f"Initializing workflow app: {app_name}")

    dirs = [
        f"apps/{app_name}/notebooks",
        f"apps/{app_name}/scripts",
        f"apps/{app_name}/modules",
        f"apps/{app_name}/docs",
        f"outputs/figures/{app_name}",
        f"outputs/tables/{app_name}",
    ]
    create_dirs(dirs)

    create_file_if_missing(
        f"apps/{app_name}/README.md",
        dedent(
            f"""\
            # {app_name}

            ## Purpose
            Describe the biological question, thesis analysis, reusable data product, or figure assembly workflow this app owns.

            ## Inputs
            - Raw datasets:
            - Interim or processed files from other apps:

            ## Outputs
            - `data/interim/`:
            - `data/processed/`:
            - `outputs/figures/{app_name}/`:
            - `outputs/tables/{app_name}/`:

            ## How to Run
            Document the intended run order here if this workflow has multiple steps.
            Run scripts from the project root, for example:

            ```bash
            python apps/{app_name}/scripts/<script_name>.py
            ```
            """
        ),
    )
    create_file_if_missing(
        f"apps/{app_name}/local_config.yaml",
        dedent(
            f"""\
            # Local configuration for app: {app_name}
            # Keep only app-specific parameters here. Global parameters belong in config/global_settings.yaml.
            """
        ),
    )
    create_file_if_missing(f"apps/{app_name}/modules/__init__.py", "")

    print(f"Workflow app '{app_name}' created successfully.")


def add_dataset(args):
    dataset_name = args.dataset_name
    ds_name_lower = dataset_name.lower()
    ds_name_upper = dataset_name.upper()
    print(f"Adding dataset: {ds_name_lower}")
    
    dirs = [f"data/raw/{ds_name_lower}"]
    create_dirs(dirs)
    
    if not CONFIG_PATH.exists():
        print(f"Error: {CONFIG_PATH} not found.")
        return

    with open(CONFIG_PATH, 'r') as f:
        lines = f.readlines()

    # Check if dataset is already registered
    if any(f"DATA_RAW_{ds_name_upper}:" in line for line in lines):
        print(f"Dataset {ds_name_upper} already exists in config.")
        return

    # Find insertion points based on section headers
    dir_idx = -1
    ds_idx = -1
    for i, line in enumerate(lines):
        if line.startswith("# 2."):
            dir_idx = i
        if line.startswith("# 4."):
            ds_idx = i

    # Insert into DIRECTORIES block
    if dir_idx != -1:
        insert_dir = dir_idx
        # Step back to avoid inserting after empty lines before the next section
        while insert_dir > 0 and lines[insert_dir-1].strip() == "":
            insert_dir -= 1
        lines.insert(insert_dir, f'  DATA_RAW_{ds_name_upper}: "data/raw/{ds_name_lower}"\n')
        
        # Shift the second index down by 1 because we added a line above it
        if ds_idx != -1:
            ds_idx += 1 

    # Insert into DATASETS block
    if ds_idx != -1:
        insert_ds = ds_idx
        while insert_ds > 0 and lines[insert_ds-1].strip() == "":
            insert_ds -= 1
        lines.insert(insert_ds, f'  {ds_name_upper}:\n    # TODO: Add dataset-specific parameters here\n')

    with open(CONFIG_PATH, 'w') as f:
        f.writelines(lines)
        
    print(f"Updated config/global_settings.yaml with '{ds_name_upper}'")

def _link_gitignored_children(src_dir, dst_dir, label, linked, skipped):
    """Symlink each child *directory* of ``src_dir`` into ``dst_dir``.

    Shared by the raw-data and outputs linking below. Only directories are
    linked (stray files like ``figure_manifest.yaml`` or ``.gitkeep`` are left
    per-worktree). Idempotent: an existing symlink is refreshed; a real
    directory already at the target is reported and left untouched, so a
    worktree that produced its own local artifacts is never clobbered.
    """
    dst_dir.mkdir(parents=True, exist_ok=True)
    for child in sorted(src_dir.iterdir()):
        if not child.is_dir():
            continue
        target = dst_dir / child.name
        if target.is_symlink():
            target.unlink()  # refresh (idempotent)
        elif target.exists():
            skipped.append(f"{label}/{child.name} (a real directory already exists here — left untouched)")
            continue
        target.symlink_to(child)
        linked.append(f"{label}/{child.name}")


def link_worktree_data(args):
    """Share the main tree's gitignored raw data and generated outputs with this git worktree.

    ``data/*`` and ``outputs/*`` are gitignored, so ``git worktree add`` yields
    an empty ``data/raw/`` and no per-app ``outputs/`` artifacts; analysis
    scripts then can't find the DepMap files or land their figures/tables in the
    canonical place. This symlinks, from the main working tree:

    * each dataset directory under ``data/raw/`` — read-shared (raw is immutable), and
    * each per-app artifact directory under every ``outputs/`` category
      (``figures/``, ``tables/``, …) — write-shared, so a worktree run's
      figures/tables land in the main tree's canonical ``outputs/`` and survive
      worktree cleanup. (This means a worktree run can overwrite canonical
      artifacts — intentional, so results aren't stranded in a throwaway tree.)

    Only gitignored leaf directories are linked; git-tracked scaffolding
    (``outputs/figure_manifest.yaml``, the ``.gitkeep`` files) stays
    per-worktree/per-branch, as do ``data/interim`` and ``data/processed``.
    Idempotent; refuses to run in the main tree; new dataset/app dirs are
    picked up automatically.
    """
    worktree = PROJECT_ROOT
    try:
        common = subprocess.run(
            ["git", "rev-parse", "--git-common-dir"],
            cwd=worktree, capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        print("Error: not inside a git repository (or git is unavailable).")
        return

    common_path = Path(common)
    if not common_path.is_absolute():
        common_path = worktree / common_path
    main_root = common_path.resolve().parent

    if main_root == worktree.resolve():
        print("You are in the MAIN working tree — the data already lives here; nothing to link.")
        return

    linked, skipped = [], []

    # Raw data: link each dataset directory (read-shared; raw is immutable).
    src_raw = main_root / "data" / "raw"
    if not src_raw.is_dir():
        print(f"Error: no data/raw in the main tree at {src_raw}.")
        return
    _link_gitignored_children(src_raw, worktree / "data" / "raw", "data/raw", linked, skipped)

    # Outputs: link each per-app artifact directory under every category
    # (figures/, tables/, …) so worktree runs write into the canonical outputs.
    src_out = main_root / "outputs"
    if src_out.is_dir():
        for category in sorted(src_out.iterdir()):
            if not category.is_dir():
                continue  # skip figure_manifest.yaml, .gitkeep, etc.
            _link_gitignored_children(
                category, worktree / "outputs" / category.name,
                f"outputs/{category.name}", linked, skipped,
            )

    # Report datasets registered in config but not present on disk in the main
    # tree. Best-effort: skipped silently if PyYAML isn't importable (e.g. a
    # minimal SessionStart-hook shell env) — the core symlinking above is
    # stdlib-only, so linking still succeeds without this report.
    try:
        import yaml
        if CONFIG_PATH.exists():
            with open(CONFIG_PATH) as f:
                raw_cfg = yaml.safe_load(f) or {}
            for key, rel in (raw_cfg.get("DIRECTORIES") or {}).items():
                if key.startswith("DATA_RAW_") and not (main_root / rel).is_dir():
                    skipped.append(f"{Path(rel).name} (registered in config but not present in the main tree)")
    except Exception:
        pass

    for name in linked:
        print(f"linked   {name}")
    for note in skipped:
        print(f"skipped  {note}")
    if not linked:
        print("Nothing to link.")
    print(f"\nMain tree: {main_root}")
    print("Raw data is read-shared and outputs are write-shared with the main tree;")
    print("data/interim and data/processed stay per-worktree.")


def main():
    parser = argparse.ArgumentParser(description="Manage the AML Mitochondrial Proteome Project")
    subparsers = parser.add_subparsers(dest="command", help="Available commands")
    subparsers.required = True

    # startapp command
    parser_startapp = subparsers.add_parser("startapp", help="Initialize a new app structure")
    parser_startapp.add_argument("app_name", help="Name of the app (e.g., rna_seq_analysis)")

    # add_dataset command
    parser_add_dataset = subparsers.add_parser("add_dataset", help="Add a new raw dataset")
    parser_add_dataset.add_argument("dataset_name", help="Name of the dataset (e.g., tcga)")

    # link_worktree_data command
    subparsers.add_parser(
        "link_worktree_data",
        help="Symlink the main tree's raw data and share per-app outputs with the current git worktree",
    )

    args = parser.parse_args()

    if args.command == "startapp":
        startapp(args)
    elif args.command == "add_dataset":
        add_dataset(args)
    elif args.command == "link_worktree_data":
        link_worktree_data(args)

if __name__ == "__main__":
    main()
