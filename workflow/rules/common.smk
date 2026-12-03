# Shared settings and helpers for every rule file (included first by the Snakefile)
import os


##  Settings  ------------------------------------------------------------------------------
NORM_METHOD = config["tensorQTL"]["norm_methods"][0]
GENO_PC     = config["tensorQTL"]["geno_pcs"]

# Jang et al. 2026 association files (downloaded by setup get_jang_singlebrain)
JANG_FULL = config["setup"]["get_jang_singlebrain"]["full_assoc"]
JANG_TOP  = config["setup"]["get_jang_singlebrain"]["top_assoc"]


##  Functions  -----------------------------------------------------------------------------
def perm_files(cell_types):
    """tensorQTL permutation output per cell type, at the final expPC (exp_pc_map)."""
    return [config["tensorQTL"]["tensorqtl_perm"]["output"].format(
                cell_type=ct, norm_method=NORM_METHOD, geno_pc=GENO_PC,
                exp_pc=config["exp_pc_map"][ct])
            for ct in cell_types]


def nom_file(cell_type, norm_method=NORM_METHOD, geno_pc=GENO_PC, exp_pc=None):
    """Concatenated tensorQTL nominal output (06 cat_tensorqtl_nom); expPC defaults to
    the final value in exp_pc_map."""
    exp_pc = config["exp_pc_map"][cell_type] if exp_pc is None else exp_pc
    return config["pseudotime"]["cat_tensorqtl_nom"]["output"].format(
        cell_type=cell_type, norm_method=norm_method, geno_pc=geno_pc, exp_pc=exp_pc)


def nom_files(cell_types):
    """06 cat_tensorqtl_nom output per cell type, at the final expPC (exp_pc_map)."""
    return [nom_file(ct) for ct in cell_types]


def strip_suffix(path, suffix):
    """Remove suffix from a config path pattern, failing loudly if it isn't there."""
    if not path.endswith(suffix):
        raise ValueError(f"Expected '{path}' to end with '{suffix}'")
    return path[: -len(suffix)]


def conda_env(name):
    """Full path of a named conda env built by 00 build_env (config conda_envs_dir)."""
    return os.path.join(config["conda_envs_dir"], name)


def manuscript_label(ct):
    """Pipeline -> manuscript cell type label (config manuscript_labels, in order)."""
    for old, new in config["manuscript_labels"].items():
        ct = ct.replace(old, new)
    return ct
