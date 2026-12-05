"""Pure formatting of publication labels and checked numerical values."""
import re

def domain_names(value):
    """Remove an accession after each domain name, preserving every domain."""
    return ", ".join(re.sub(r"\s+(?:PF|TIGR)\d+$", "", part.strip())
                     for part in str(value).split(","))

def format_claim(key, value):
    if re.fullmatch(r'allele_delta_.+_(estimate|low|high)_pct', key):
        return f'{value:.2f}'
    return f'{value:,}' if isinstance(value, int) else str(value)
