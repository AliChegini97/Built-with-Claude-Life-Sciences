import yaml
import os
from pathlib import Path

def load_config():
    # Find the root of the project (assuming this file is in shared_utils/python)
    current_dir = Path(__file__).resolve().parent
    project_root = current_dir.parent.parent
    
    config_path = project_root / "config" / "global_settings.yaml"
    
    if not config_path.exists():
        raise FileNotFoundError(f"Configuration file not found at {config_path}")
        
    with open(config_path, "r") as f:
        config = yaml.safe_load(f)
        
    # Convert relative paths in DIRECTORIES to absolute paths based on project root
    if "DIRECTORIES" in config:
        for key, value in config["DIRECTORIES"].items():
            if isinstance(value, str):
                config["DIRECTORIES"][key] = str(project_root / value)
            
    return config

def get_default_release(cfg=None):
    """Return the project-wide default DepMap release (single source of truth).

    Reads ``GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE`` from ``global_settings.yaml`` so
    every pipeline entry point defaults to the same release. Falls back to
    ``"DEPMAP25Q3"`` if the key is absent. Pass ``cfg`` to avoid re-reading the
    config when one is already loaded.
    """
    if cfg is None:
        cfg = load_config()
    return cfg.get("GLOBAL_VARS", {}).get("DEFAULT_DEPMAP_RELEASE", "DEPMAP25Q3")


def require_release_data(release=None, cfg=None):
    """Fail fast (with an actionable message) if a release's raw data is absent.

    ``data/`` is gitignored, so a fresh ``git worktree`` starts with an empty
    ``data/raw/`` and pipelines would otherwise crash deep inside ``pd.read_csv``
    with a confusing path error. Call this at the top of a data-loading entry
    point to surface the problem immediately and point the user at
    ``./manage.py link_worktree_data``.

    ``release`` is the config key suffix (e.g. ``"DEPMAP25Q3"``); it defaults to
    the project-wide default release. Returns the resolved raw-data ``Path`` on
    success. Pass ``cfg`` to avoid re-loading the config.
    """
    if cfg is None:
        cfg = load_config()
    if release is None:
        release = get_default_release(cfg)
    dir_key = f"DATA_RAW_{release}"
    raw_dir = cfg.get("DIRECTORIES", {}).get(dir_key)
    if raw_dir is None:
        raise KeyError(
            f"{dir_key} is not registered in config/global_settings.yaml; "
            f"add it with `./manage.py add_dataset {release.lower()}`."
        )
    raw_path = Path(raw_dir)
    if not raw_path.is_dir() or not any(raw_path.iterdir()):
        raise FileNotFoundError(
            f"Raw data for {release} not found (or empty) at {raw_path}.\n"
            f"If you are in a git worktree, run:  ./manage.py link_worktree_data\n"
            f"(data/ is gitignored, so worktrees start without the raw DepMap files.)\n"
            f"Otherwise, place the {release} files under {raw_path}."
        )
    return raw_path


# Example usage (if run directly):
if __name__ == "__main__":
    cfg = load_config()
    print("Loaded configuration:")
    for section, vars in cfg.items():
        print(f"\n[{section}]")
        for k, v in vars.items():
            print(f"{k}: {v}")
