#!/usr/bin/env python3
"""audit_conversion.py - Audit database conversion completeness.

Compare attribute keywords in the source .dat file with the fields retained in the converted JSON.
Report attributes lost in conversion. Usage:
    python audit_conversion.py <dat_path> <json_path> [--verbose]

Checks:
1. Count attribute-keyword occurrences within each block (SOLUTION_SPECIES/PHASES/EXCHANGE_SPECIES/SURFACE_SPECIES/RATES/PITZER/
   LLNL_AQUEOUS_MODEL_PARAMETERS/NAMED_EXPRESSIONS/GAS_PHASE).
2. Count JSON entries containing the corresponding fields.
3. Report attributes found in the .dat file but missing from the JSON.

If an attribute occurs N times in the .dat file, at least N JSON entries should have a corresponding field.
Count species attributes once per entry, even if they have multiple values. Report any shortfall.
"""
import json, sys, re, os
from collections import Counter

sys.stdout.reconfigure(encoding='utf-8')

BLOCK_HEADERS = [
    'SOLUTION_MASTER_SPECIES', 'SOLUTION_SPECIES', 'PHASES',
    'EXCHANGE_MASTER_SPECIES', 'EXCHANGE_SPECIES',
    'SURFACE_MASTER_SPECIES', 'SURFACE_SPECIES', 'GAS_PHASE',
    'RATES', 'KINETICS', 'PITZER', 'LLNL_AQUEOUS_MODEL_PARAMETERS',
    'NAMED_EXPRESSIONS', 'KNOBS', 'SELECTED_OUTPUT', 'USER_GRAPH',
    'PRINT', 'END',
]

# Attribute keyword → (target block, list of JSON fields, per_entry counting mode)
# In LLNL databases, -llnl_gamma also provides the Debye–Hückel a0 (the older converter populated activity in mixed cases).
# Count either activity or llnl_gamma.
ATTR_MAP = {
    'log_k':       ('all', ['log_k_25C'], True),
    'delta_h':     ('all', ['delta_h'], True),
    'delta_H':     ('all', ['delta_h'], True),
    'analytic':    ('all', ['analytic'], True),
    'analytical':  ('all', ['analytic'], True),
    'analytical_expression': ('all', ['analytic'], True),
    'gamma':       ('sp', ['activity', 'llnl_gamma'], True),
    'dw':          ('sp', ['dw'], True),
    'viscosity':   ('sp', ['viscosity'], True),
    'Vm':          ('sp+ph', ['Vm'], True),
    'no_check':    ('sp', ['no_check'], True),
    'mole_balance': ('sp', ['mole_balance'], True),
    'mass_balance': ('sp', ['mole_balance'], True),
    'alt_names':   ('sp', ['alt_names'], True),
    'llnl_gamma':  ('sp', ['llnl_gamma'], True),
    'co2_llnl_gamma': ('sp', ['co2_llnl_gamma'], True),
    'add_logk':    ('sp', ['add_logk'], True),
    'T_c':         ('ph', ['pr_eos.T_c'], True),
    'P_c':         ('ph', ['pr_eos.P_c'], True),
    'Omega':       ('ph', ['pr_eos.Omega'], True),
}

# Use negative lookarounds to avoid cross-matches between -CO2_llnl_gamma, llnl_gamma, and gamma.
LOOKBEHIND_KEYS = ('gamma', 'llnl_gamma', 'co2_llnl_gamma')


def parse_blocks(dat_path):
    lines = open(dat_path, encoding='utf-8', errors='replace').read().split('\n')
    blocks = {}
    cur = None
    for line in lines:
        up = line.strip().upper()
        if up in BLOCK_HEADERS:
            cur = None if up == 'END' else up
            if cur is not None:
                blocks[cur] = []
            continue
        if cur is not None:
            blocks[cur].append(line)
    return blocks


def count_attr_in_block(lines, key):
    """Count entries containing the attribute key in a block, once per entry, to match JSON field counts.
    Lines containing '=' start entries in reaction blocks. Unindented lines start entries in header blocks.
    Negative lookarounds prevent substring matches, such as llnl_gamma matching CO2_llnl_gamma."""
    if key in LOOKBEHIND_KEYS:
        pat = re.compile(r'(?<![\w-])-?\s*' + re.escape(key) + r'\b', re.IGNORECASE)
    else:
        pat = re.compile(r'-?\s*' + re.escape(key) + r'\b', re.IGNORECASE)
    count = 0
    in_entry = False
    counted = False
    for raw in lines:
        s = raw.strip()
        if not s or s.startswith('#'):
            continue
        is_header = raw and not raw[0].isspace() and not s.startswith('#')
        if '=' in raw.split('#')[0]:
            in_entry = True
            counted = False
            if pat.search(raw):
                count += 1
                counted = True
        elif is_header and not s.startswith('-'):
            in_entry = True
            counted = False
            if pat.search(raw):
                count += 1
                counted = True
        else:
            if in_entry and not counted and pat.search(raw):
                count += 1
                counted = True
    return count


def json_field_count(db, fields):
    """Count JSON entries with any requested field. Accept one field name or a list of alternatives.
    Dotted field paths such as pr_eos.T_c are supported. Zero and False count as present; None and empty containers do not."""
    if isinstance(fields, str):
        fields = [fields]
    n = 0
    for entry in db.get('species', []) + db.get('phases', []):
        hit = False
        for field in fields:
            val = entry
            ok = True
            for part in field.split('.'):
                if not isinstance(val, dict) or part not in val:
                    ok = False
                    break
                val = val[part]
            if ok and val is not None and val != [] and val != {}:
                hit = True
                break
        if hit:
            n += 1
    return n


def audit(dat_path, json_path, verbose=False):
    blocks = parse_blocks(dat_path)
    with open(json_path, encoding='utf-8') as f:
        db = json.load(f)

    n_species = len(db.get('species', []))
    n_phases = len(db.get('phases', []))
    n_rates = len(db.get('rates', {}))
    n_named = len(db.get('named_expressions', {}))
    n_llnl = len(db.get('llnl', {}))

    print(f"=== Audit: {os.path.basename(dat_path)} -> {os.path.basename(json_path)} ===")
    print(f"JSON: {n_species} species, {n_phases} phases, {n_rates} rates, "
          f"{n_named} named_expr, {n_llnl} llnl tables, schema {db.get('schema_version')}")

    issues = []
    for key, (scope, fields, per_entry) in ATTR_MAP.items():
        if scope == 'sp+ph':
            dat_n = count_attr_in_block(blocks.get('SOLUTION_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('EXCHANGE_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('SURFACE_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('PHASES', []), key)
        elif scope == 'sp':
            dat_n = count_attr_in_block(blocks.get('SOLUTION_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('EXCHANGE_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('SURFACE_SPECIES', []), key)
        elif scope == 'ph':
            dat_n = count_attr_in_block(blocks.get('PHASES', []), key)
        else:
            dat_n = count_attr_in_block(blocks.get('SOLUTION_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('EXCHANGE_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('SURFACE_SPECIES', []), key) + \
                    count_attr_in_block(blocks.get('PHASES', []), key)
        json_n = json_field_count(db, fields)
        status = 'OK' if json_n >= dat_n else 'MISSING'
        if status == 'MISSING':
            issues.append((key, dat_n, json_n))
        print(f"  [{status:7s}] {key:24s} .dat entries={dat_n:5d}  JSON fields={json_n:5d}")

    # Check the special RATES and LLNL blocks and NAMED_EXPRESSIONS.
    def rate_names(blk_lines):
        names = []
        for raw in blk_lines:
            s = raw.strip()
            if (s and not s.startswith('#') and not raw[0].isspace()
                    and not s.startswith('-') and '=' not in s
                    and not re.match(r'^\d', s)):
                names.append(s.split()[0])
        return names
    rn = rate_names(blocks.get('RATES', []))
    n_rates_json = len(db.get('rates', {}))
    ok_rates = n_rates_json >= len(rn)
    print(f"  [{'OK' if ok_rates else 'MISSING':7s}] RATES              .dat definitions={len(rn):5d}  JSON={n_rates_json:5d}")
    if not ok_rates:
        issues.append(('RATES', len(rn), n_rates_json))
    if 'LLNL_AQUEOUS_MODEL_PARAMETERS' in blocks and not n_llnl:
        issues.append(('LLNL_AQUEOUS_MODEL_PARAMETERS', 1, 0))
        print("  [MISSING] LLNL_AQUEOUS_MODEL_PARAMETERS is present but JSON has no llnl table")
    if 'NAMED_EXPRESSIONS' in blocks and not n_named:
        issues.append(('NAMED_EXPRESSIONS', 1, 0))
        print("  [MISSING] NAMED_EXPRESSIONS is present but JSON has no named_expressions")

    print()
    if issues:
        print("❌ Missing fields:")
        for key, dn, jn in issues:
            print(f"   - {key}: .dat={dn} vs JSON={jn}")
        return 1
    print("✅ All .dat attributes are represented in the JSON fields")
    return 0


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(audit(sys.argv[1], sys.argv[2], verbose='--verbose' in sys.argv))
