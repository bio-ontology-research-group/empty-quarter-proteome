"""Pure formatting of publication labels and checked numerical values."""
import re

def domain_names(value):
    """Remove an accession after each domain name, preserving every domain."""
    return ", ".join(re.sub(r"\s+(?:PF|TIGR)\d+$", "", part.strip())
                     for part in str(value).split(","))

def format_claim(key, value):
    if re.fullmatch(r'allele_delta_.+_(estimate|low|high)_pct', key):
        return f'{value:.2f}'
    if re.fullmatch(r'(bc_.+|batch_.+_r|hydro_.+|thermo_pnps_.+|qaidam_duf.+|conv_fitch_.+|env_ph_res_ogt_.+)', key):
        s = f'{float(value):.2f}'
        return s.replace('-', r'\ensuremath{-}') if s.startswith('-') else s
    if re.fullmatch(r'(env_ph_res_frac_pi_.+|env_ftemp_res_ogt_.+|env_duf.+_ph_.+|qaidam_.+_min_q)', key):
        s = f'{float(value):.3f}'
        return s.replace('-', r'\ensuremath{-}') if s.startswith('-') else s
    if re.fullmatch(r'fitness_.*_prec20.*', key):
        s = f'{float(value):.4f}'
        return s.replace('-', r'\ensuremath{-}') if s.startswith('-') else s
    if re.fullmatch(r'fitness_.*_brier.*', key):
        s = f'{float(value):.6f}'
        return s.replace('-', r'\ensuremath{-}') if s.startswith('-') else s
    if re.fullmatch(r'(bench_gain_.+|thermo_dark_median_pct|other_archaea_dark_median_pct|bacteria_dark_median_pct|thermo_sp_or.*|thermo_ext_sp_or.*|env_.+_resid_pct)', key):
        s = f'{float(value):.1f}'
        return s.replace('-', r'\ensuremath{-}') if s.startswith('-') else s
    return f'{value:,}' if isinstance(value, int) else str(value)
