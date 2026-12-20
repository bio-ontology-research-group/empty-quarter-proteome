"""Taxonomic strata matching the primary habitat screen's progressive fallback."""
import pandas as pd

def family_strata(tax):
    """Use the first assigned rank from family to domain; preserve screen labels."""
    ranks = ['domain', 'phylum', 'class', 'order', 'family']
    names = tax.loc[:, range(5)].apply(lambda col: col.str[3:].replace('', float('nan')))
    def choose(row):
        for i in range(4, -1, -1):
            value = row[i]
            if isinstance(value, str) and value not in ('', 'NA'):
                return ranks[i][0] + '__' + value + ('' if i == 4 else '|' + str(row[3]))
        raise ValueError('Taxonomy lacks every rank through domain')
    return names.apply(choose, axis=1)
