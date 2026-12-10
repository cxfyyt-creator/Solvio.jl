#!/usr/bin/env python3
"""dat2json.py v2 - Rebuild GeoChem schema 0.2 JSON losslessly from official PHREEQC .dat files.

Changes from v1 (August 2026 audit):
1. Retain species `-Vm` values (SUPCRT/Millero partial molar volumes). The earlier converter retained only phase -Vm.
2. Match attributes case-insensitively. The earlier parser dropped uppercase `-delta_H` in llnl.dat, leaving 1215 phase enthalpies at 0.
3. Preserve raw RATES/BASIC text (kinetic expressions from phreeqc, wateq4f, and llnl).
4. Preserve LLNL_AQUEOUS_MODEL_PARAMETERS tables (dh_a/dh_b/bdot/co2_coefs).
5. Preserve NAMED_EXPRESSIONS referenced by -add_logk.
6. Preserve species `-no_check`, `-mole_balance`, `-alt_names`, `-llnl_gamma`, `-CO2_llnl_gamma`, and `-add_logk`.
7. Preserve the original records in GAS_PHASE blocks.
8. Record units for phase `-Vm` (cm3/mol and others).
9. Keep dw and viscosity. The v1 converter already retained them; see types.jl/loader.jl for the v0.2 loader update.

Usage: python dat2json.py <input.dat> <output.json> <dbname>
Completeness audit: python audit_conversion.py (compare .dat attributes with fields retained in JSON).
"""
import json, sys, re, os
sys.stdout.reconfigure(encoding='utf-8')
KCAL_TO_KJ = 4.184

# ========== Block recognition ==========
BLOCK_HEADERS = [
    'SOLUTION_MASTER_SPECIES', 'SOLUTION_SPECIES', 'PHASES',
    'EXCHANGE_MASTER_SPECIES', 'EXCHANGE_SPECIES',
    'SURFACE_MASTER_SPECIES', 'SURFACE_SPECIES', 'GAS_PHASE',
    'RATES', 'KINETICS', 'PITZER', 'LLNL_AQUEOUS_MODEL_PARAMETERS',
    'NAMED_EXPRESSIONS', 'KNOBS', 'SELECTED_OUTPUT', 'USER_GRAPH',
    'PRINT', 'END',
    # Ignoring either of these headers caused its contents to leak into the preceding block:
    #   GAS_BINARY_PARAMETERS follows PHASES in phreeqc.dat and pitzer.dat.
    #   Its header and 10 interaction rows were parsed as phases, creating 10 spurious `H2O(g)` entries.
    #   （reaction = products = {H2O(g): 1.0}, log_k = 0）。
    #   The later entries overwrote the real H2O(g) in Julia's ph_dict[name]:
    #   log_k 1.506 -> 0, T_c 647.3 -> 0, and P_c 217.6 -> 0, losing the PR EOS parameters.
    #   MEAN_GAMMAS likewise follows SURFACE_SPECIES and can contaminate the surface species table.
    # The solver currently consumes neither binary gas interaction parameters nor mean activity coefficients.
    # Recognize both blocks to keep their records out of adjacent blocks.
    'GAS_BINARY_PARAMETERS', 'MEAN_GAMMAS',
]
# These blocks contain entries separated by '=' or unindented lines. Other blocks are tables or raw text.
RXN_BLOCKS = ('SOLUTION_SPECIES', 'EXCHANGE_SPECIES', 'SURFACE_SPECIES')
HEADER_BLOCKS = ('PHASES', 'GAS_PHASE', 'KINETICS', 'RATES')
RAW_BLOCKS = ('RATES', 'KINETICS', 'NAMED_EXPRESSIONS')


def parse_blocks(dat_path):
    """Split a .dat file into top-level blocks. Return {block_name: [raw_lines]}, preserving comments and blank lines."""
    with open(dat_path, encoding='utf-8', errors='replace') as handle:
        lines = handle.read().split('\n')
    blocks = {}
    cur = None
    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        up = s.upper()
        if up in BLOCK_HEADERS:
            cur = None if up == 'END' else up
            if cur is not None:
                blocks[cur] = []
            i += 1
            continue
        if cur is not None:
            blocks[cur].append(lines[i])
        i += 1
    return blocks


def collect_entries(entries, split_by='rxn'):
    """Split a block into entries.
    split_by='rxn': a line containing '=' starts a species entry (both formats are supported).
    split_by='header': an unindented line starts a phase or master-species entry.
    Split at '#' before checking for '=' so comments do not start new entries.
    """
    result = []
    cur = None
    for raw in entries:
        if split_by == 'rxn':
            is_new = '=' in raw.split('#')[0]
        else:
            is_new = raw and not raw[0].isspace() and not raw.strip().startswith('#')
        if is_new:
            if cur is not None:
                result.append(cur)
            cur = {'raw': raw.strip(), 'attrs': []}
        else:
            if cur is not None:
                # Strip comments and whitespace from attributes. Keep the original line for regex extraction.
                cur['attrs'].append(raw.split('#')[0].strip())
    if cur is not None:
        result.append(cur)
    return result


def parse_formula(formula):
    """Parse a chemical formula into a dictionary of elements.

    Add the contributions of each hydrate group, as in ``CaSO4:2H2O`` and ``MgSO4·7H2O``.
    A group can start with a multiplier (``2H2O`` represents two H2O).

    R4.2 fix: the former ``.replace(':', '')`` turned ``CaSO4:2H2O`` into
    ``CaSO42H2O``, which treated ``O42`` as a subscript and silently merged the water of hydration into O.
    This disagreed with Julia's ``_phase_elements``, which supplies the conservation inventory.
    """
    s = formula.replace('·', ':')
    if ':' in s:
        out = {}
        for part in s.split(':'):
            if not part:
                continue
            mul = 1.0
            body = part
            m = re.match(r'^(\d+(?:\.\d+)?)(.+)$', part)
            if m:
                mul = float(m.group(1))
                body = m.group(2)
            for el, v in parse_formula(body).items():
                out[el] = out.get(el, 0.0) + v * mul
        return out
    out = {}
    i = 0
    while i < len(s):
        c = s[i]
        if c == '(':
            j = i + 1; depth = 1
            while j < len(s) and depth > 0:
                if s[j] == '(': depth += 1
                elif s[j] == ')': depth -= 1
                j += 1
            sub = s[i + 1:j - 1]
            k = j; num_s = ''
            while k < len(s) and (s[k].isdigit() or s[k] == '.'):
                num_s += s[k]; k += 1
            mul = float(num_s) if num_s else 1.0
            subel = parse_formula(sub)
            for el, v in subel.items():
                out[el] = out.get(el, 0) + v * mul
            i = k
        elif c.isalpha() and c.isupper():
            j = i + 1
            if j < len(s) and s[j].islower():
                j += 1
            el = s[i:j]
            k = j; num_s = ''
            while k < len(s) and (s[k].isdigit() or s[k] == '.'):
                num_s += s[k]; k += 1
            num = float(num_s) if num_s else 1.0
            out[el] = out.get(el, 0) + num
            i = k
        else:
            i += 1
    return {k: float(v) for k, v in out.items()}


def charge_from_name(name):
    m = re.search(r'([+-])(\d*)$', name)
    if not m:
        return 0.0
    sign = -1 if m.group(1) == '-' else 1
    num = int(m.group(2)) if m.group(2) else 1
    return float(sign * num)


def parse_rxn_ordered(raw):
    """Parse 'A + B = C + D' into an ordered list of reactant (name, coefficient) pairs and a product dictionary.

    Preserve order: PHREEQC uses the first reactant for the phase formula.
    Remove it by position because a solid or gas formula can share the name of an aqueous species.
    For example, ``CO2(g)`` is written as ``CO2 = CO2``, with gaseous CO2 on the left and aqueous CO2 on the right.
    Removing by name would cancel both and yield zero net stoichiometry.
    """
    # Inline comments are not part of PHREEQC's equation. Leaving them in the
    # right-hand side creates phantom product species from annotation words.
    s = raw.split('#', 1)[0].strip()
    s = re.sub(r'\(charge\)', '', s, flags=re.IGNORECASE)
    if '=' not in s:
        name = s.strip()
        return [(name, 1.0)], {name: 1.0}
    lhs, rhs = s.split('=', 1)

    def parse_side(side):
        out = {}
        order = []
        # A species name may itself begin with a parenthesized group, e.g.
        # ``(CO2)2``. Starting tokens only at letters silently drops that
        # opening parenthesis and makes the product key differ from its name.
        tokens = re.findall(r'([-+]?\d*\.?\d+)?\s*([A-Za-z(][\w()+\-\[\].:]*)', side)
        for coef_str, sp in tokens:
            sp = sp.strip()
            if not sp or sp in ('+', '-'):
                continue
            coef = float(coef_str) if coef_str and coef_str not in ('+', '-') else 1.0
            if sp not in out:
                order.append(sp)
            out[sp] = out.get(sp, 0) + coef
        return out, order

    lout, lorder = parse_side(lhs)
    rout, _ = parse_side(rhs)
    return [(nm, lout[nm]) for nm in lorder], rout


def parse_rxn(raw):
    """Parse 'A + B = C + D' into (reactants, products), preserving the original interface."""
    ordered, prod = parse_rxn_ordered(raw)
    return {nm: c for nm, c in ordered}, prod


def aqueous_stoich(reactants_ordered, products):
    """Net stoichiometry nu_i = products_i − reactants_i, excluding the phase itself.

    Remove the phase itself at ``reactants_ordered[0]``. See ``parse_rxn_ordered``.
    This is the source of stoichiometry for IAP/SI, the PP Jacobian, and reaction volumes at temperature and pressure.
    Do not reconstruct it from an unordered Julia ``Dict``.
    """
    nu = {}
    for nm, coef in products.items():
        nu[nm] = nu.get(nm, 0.0) + coef
    for nm, coef in reactants_ordered[1:]:
        nu[nm] = nu.get(nm, 0.0) - coef
    return {nm: value for nm, value in nu.items() if abs(value) > 1e-15}


# ========== Case-insensitive attribute extraction ==========

def _find_attr(attrs, key):
    """Find a -key or key attribute, ignoring case. Return the entire line or None."""
    k = key.lower()
    for a in attrs:
        m = re.match(r'-?\s*([A-Za-z_0-9]+)', a)
        if m and m.group(1).lower() == k:
            return a
    return None


def attr_num(attrs, key):
    """Parse -key <num> as a float. Accept the WATEQ4F form without a leading hyphen."""
    for a in attrs:
        m = re.search(r'-?%s\s+([-\d.eE+]+)' % key, a, re.IGNORECASE)
        if m:
            return float(m.group(1))
    return None


def attr_dh(attrs):
    """Parse -delta_h <num> [kcal|kJ|cal|J] in kJ/mol. Match case-insensitively to retain LLNL -delta_H."""
    for a in attrs:
        m = re.search(r'-?delta[_ ]?h\s+([-\d.eE+]+)', a, re.IGNORECASE)
        if m:
            v = float(m.group(1))
            is_kj = bool(re.search(r'-?delta[_ ]?h\s+[-\d.eE+]+\s+[kK][jJ]', a))
            is_cal = bool(re.search(r'-?delta[_ ]?h\s+[-\d.eE+]+\s+[cC]al', a))
            is_j = bool(re.search(r'-?delta[_ ]?h\s+[-\d.eE+]+\s+[jJ]\b', a))
            if is_kj:
                return v
            if is_cal:
                return v * KCAL_TO_KJ / 1000.0
            if is_j:
                return v / 1000.0
            return v * KCAL_TO_KJ  # PHREEQC defaults to kcal
    return None


def attr_analytic(attrs):
    result = None
    for a in attrs:
        m = re.search(r'-?analyt(?:ical_expression|ical|ic)\s+([-\d.eE+ ]+)', a, re.IGNORECASE)
        if m:
            # PHREEQC accepts both -analytic and -analytical_expression;
            # when both occur in one entry, the later definition is active.
            result = [float(x) for x in m.group(1).split()]
    return result


def attr_gamma(attrs):
    result = None
    for a in attrs:
        m = re.search(r'-?gamma\s+([-\d.eE+ ]+)', a, re.IGNORECASE)
        if m:
            vals = [float(x) for x in m.group(1).split()]
            result = {'model': 'debye_huckel', 'a': vals[0], 'b': vals[1] if len(vals) > 1 else 0.0}
    return result


def attr_vm(attrs):
    """Parse -Vm <coeffs...> [unit] into (coeffs, unit). Units: cm3/mol (default), dm3/mol, m3/mol, or J/bar/mol.
    A unit can contain digits, as in cm3/mol, but must contain a letter. Otherwise a trailing numeric coefficient
    such as 1 in -Vm ... -6.12e-3 1 could be mistaken for a unit. Try parsing with a unit first, then as coefficients only."""
    for a in attrs:
        m = re.search(r'-?[Vv][Mm]\s+([-\d.eE+ ]+?)\s*([a-zA-Z0-9/]*[a-zA-Z][a-zA-Z0-9/]*)\s*$', a)
        unit = None
        if m:
            unit = m.group(2).strip()
        if not m:
            m = re.search(r'-?[Vv][Mm]\s+([-\d.eE+ ]+)\s*$', a)
        if m:
            coeffs = []
            for t in m.group(1).split():
                try:
                    coeffs.append(float(t))
                except ValueError:
                    break
            return coeffs, (unit or 'cm3/mol')
    return None, None


def attr_num_list(attrs, key, max_n=None):
    """-key <num...> -> [float]"""
    for a in attrs:
        m = re.search(r'-?%s\s+([-\d.eE+ ]+)' % key, a, re.IGNORECASE)
        if m:
            vals = [float(x) for x in m.group(1).split()]
            return vals[:max_n] if max_n else vals
    return None


def attr_flags(attrs, *keys):
    """Read a boolean attribute such as -no_check."""
    for a in attrs:
        m = re.match(r'-?\s*([A-Za-z_0-9]+)', a)
        if m and m.group(1).lower() in keys:
            return True
    return False


def attr_mole_balance(attrs):
    """-mole_balance / -mass_balance <element> [coef] -> {element: coef}"""
    for a in attrs:
        m = re.search(r'-?m(?:ass|ole)_balance\s+([A-Za-z][\w()+\-]*)(?:\s+([-\d.eE+]+))?', a, re.IGNORECASE)
        if m:
            el = m.group(1)
            coef = float(m.group(2)) if m.group(2) else 1.0
            return {el: coef}
    return None


def attr_alt_names(attrs):
    for a in attrs:
        m = re.search(r'-?alt_names\s+(.+)', a, re.IGNORECASE)
        if m:
            return [t.strip() for t in m.group(1).split() if t.strip()]
    return None


def attr_add_logk(attrs):
    """Parse one or more -add_logk <name> [coef] attributes into [{name, coef}]."""
    out = []
    for a in attrs:
        m = re.search(r'-?add_logk\s+([A-Za-z_][\w]*)(?:\s+([-\d.eE+]+))?', a, re.IGNORECASE)
        if m:
            out.append({'name': m.group(1), 'coef': float(m.group(2)) if m.group(2) else 1.0})
    return out or None


def attr_single(attrs, key):
    """-key <num> -> float（-llnl_gamma / -CO2_llnl_gamma）"""
    return attr_num(attrs, key)


# ========== Block parsers ==========

def parse_master_species(entries):
    result = []
    for e in collect_entries(entries, 'header'):
        parts = e['raw'].split()
        if len(parts) < 2:
            continue
        el = parts[0]
        if el.startswith('#'):
            continue
        ms = parts[1]
        alk = float(parts[2]) if len(parts) > 2 and not parts[2].startswith('#') else 0.0
        gfw_f = parts[3] if len(parts) > 3 and not parts[3].startswith('#') else el
        gfw = float(parts[4]) if len(parts) > 4 and not parts[4].startswith('#') else None
        result.append({
            'element': el, 'master_species': ms,
            'alkalinity_contribution': alk,
            'gfw_formula': gfw_f, 'gfw': gfw,
        })
    return result


def parse_species(entries, db_name):
    result = []
    for e in collect_entries(entries, 'rxn'):
        raw = e['raw']
        if raw.startswith('#'):
            continue
        rct, prod = parse_rxn(raw)
        if not rct or not prod:
            continue
        # PHREEQC defines the species on the product side of "=".
        name = raw.split('=')[-1].strip() if '=' in raw else raw.strip()
        name = re.sub(r'\s*\([cC]harge\)', '', name).strip()
        name = name.split()[0] if name.split() else name
        attrs = e['attrs']
        lgk = attr_num(attrs, 'log_k') or 0.0
        dH = attr_dh(attrs)
        an = attr_analytic(attrs)
        ga = attr_gamma(attrs)
        dw = attr_num_list(attrs, 'dw')
        visc = attr_num_list(attrs, 'viscosity')
        vm, vm_unit = attr_vm(attrs)
        entry = {
            'name': name,
            'reaction': rct,
            'products': prod,
            'charge': charge_from_name(name),
            'log_k_25C': lgk,
        }
        if dH is not None:
            entry['delta_h'] = {'value': dH, 'unit': 'kJ'}
        if an:
            entry['analytic'] = {'coeffs': an}
        if ga:
            entry['activity'] = ga
        if dw:
            entry['dw'] = {'coeffs': dw}
        if visc:
            entry['viscosity'] = {'coeffs': visc}
        if vm:
            entry['Vm'] = {'coeffs': vm, 'units': vm_unit}
        if attr_flags(attrs, 'no_check'):
            entry['no_check'] = True
        mb = attr_mole_balance(attrs)
        if mb:
            entry['mole_balance'] = mb
        alts = attr_alt_names(attrs)
        if alts:
            entry['alt_names'] = alts
        lg = attr_single(attrs, 'llnl_gamma')
        if lg is not None:
            entry['llnl_gamma'] = lg
        # -CO2_llnl_gamma is a valueless flag for the gamma treatment of CO2-related half-reactions.
        if attr_flags(attrs, 'co2_llnl_gamma'):
            entry['co2_llnl_gamma'] = True
        al = attr_add_logk(attrs)
        if al:
            entry['add_logk'] = al
        result.append(entry)
    return result


def parse_phases(entries, db_name):
    result = []
    for e in collect_entries(entries, 'header'):
        raw = e['raw']
        if raw.startswith('#'):
            continue
        name = raw.split()[0]
        attrs = e['attrs']
        ordered, rct, prod = None, None, None
        if '=' in raw:
            ordered, prod = parse_rxn_ordered(raw)
            rct = {nm: c for nm, c in ordered}
        else:
            for a in attrs:
                if a and not a.startswith('-'):
                    ordered, prod = parse_rxn_ordered(a)
                    rct = {nm: c for nm, c in ordered}
                    break
        if rct is None:
            ordered, prod = [(name, 1.0)], {name: 1.0}
            rct = {name: 1.0}
        # PHREEQC uses the first reactant on the left-hand side as the phase formula.
        # Across 1694 phases in four databases, the first reactant coefficient was always 1.
        # H2O resembles an aqueous species name but is the correct formula for H2O(g) and Ice.
        # Store the formula explicitly so downstream consumers need not infer it from iteration order in an unordered Julia Dict.
        formula = ordered[0][0] if ordered else name
        lgk = attr_num(attrs, 'log_k') or 0.0
        dH = attr_dh(attrs)
        an = attr_analytic(attrs)
        vm, vm_unit = attr_vm(attrs)
        entry = {
            'name': name,
            'formula': formula,
            'reaction': rct,
            'products': prod,
            # Net stoichiometry excludes the phase itself. IAP/SI, the PP Jacobian, and reaction volumes
            # share this record to avoid divergent reconstructions from unordered dictionaries.
            'aqueous_stoich': aqueous_stoich(ordered, prod),
            'charge': 0.0,
            'log_k_25C': lgk,
        }
        if dH is not None:
            entry['delta_h'] = {'value': dH, 'unit': 'kJ'}
        if an:
            entry['analytic'] = {'coeffs': an}
        if vm:
            entry['Vm'] = {'coeffs': vm, 'units': vm_unit}
        # Peng–Robinson EOS gas parameters (see gases.cpp:382-406)
        tc = attr_num(attrs, 'T_c') or 0.0
        pc = attr_num(attrs, 'P_c') or 0.0
        om = attr_num(attrs, 'Omega') or 0.0
        tc2 = attr_num(attrs, 'T_c2') or 0.0
        pc2 = attr_num(attrs, 'P_c2') or 0.0
        if tc != 0.0 or pc != 0.0 or tc2 != 0.0 or pc2 != 0.0:
            pr = {'T_c': tc, 'P_c': pc, 'Omega': om}
            if tc2 != 0.0:
                pr['T_c2'] = tc2
            if pc2 != 0.0:
                pr['P_c2'] = pc2
            entry['pr_eos'] = pr
        result.append(entry)
    return result


def parse_exchange(entries):
    return parse_species(entries, 'exchange')


def parse_master_species_generic(entries, prefix):
    result = []
    for e in collect_entries(entries, 'header'):
        parts = e['raw'].split()
        if len(parts) < 2:
            continue
        el = parts[0]
        if el.startswith('#'):
            continue
        ms = parts[1]
        result.append({
            'element': el, 'master_species': ms,
            'alkalinity_contribution': 0.0,
            'gfw_formula': el, 'gfw': None,
        })
    return result


def parse_pitzer(entries):
    """Parse a PITZER block. A -TYPE header precedes lines of 'speciesA speciesB [speciesC] a0 a1 ... a5'.
    Types: b0 b1 b2 c0 theta lambda zeta psi macinnes redox pe alphas mu eta etheta use_etheta aphi"""
    result = []
    cur_type = None
    for raw in entries:
        s = raw.split('#')[0].strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('-'):
            cur_type = s[1:].strip().lower()
            continue
        parts = s.split()
        if not parts:
            continue
        specs = []
        vals = []
        for p in parts:
            try:
                float(p)
                vals.append(float(p))
            except ValueError:
                specs.append(p)
        if not specs and not vals:
            continue
        entry = {'type': cur_type or '', 'species': specs, 'a': vals}
        result.append(entry)
    return result


def parse_rates(entries):
    """Map RATES phase names to raw BASIC text, including comments and indentation for a future interpreter.
    An entry name starts an unindented line with no leading comment marker, hyphen, or digit, and no '='.
    Numbered BASIC statements such as '1 REM ...' and '10 dif_temp = ...' are often unindented in .dat files.
    Exclude them from the entry-name rule by checking for leading digits and '='."""
    result = {}
    cur = None
    buf = []
    for raw in entries:
        s = raw.strip()
        if (s and not s.startswith('#') and not raw[0].isspace()
                and not s.startswith('-')
                and '=' not in s
                and not re.match(r'^\d', s)):
            if cur is not None:
                result[cur] = '\n'.join(buf)
            cur = s.split()[0]
            buf = []
        else:
            if cur is not None:
                buf.append(raw)
    if cur is not None:
        result[cur] = '\n'.join(buf)
    return result


def parse_named_expressions(entries):
    """Map NAMED_EXPRESSIONS names to their original block text.
    Names can be indented, as in '\tLog_K_O2'. After stripping whitespace, identify names by
    an initial letter or underscore and the absence of '-' and '='. Attribute lines start with '-'."""
    result = {}
    cur = None
    buf = []
    for raw in entries:
        s = raw.strip()
        if not s or s.startswith('#'):
            if cur is not None:
                buf.append(raw)
            continue
        if s.startswith('-'):
            if cur is not None:
                buf.append(raw)
        elif '=' not in s and re.match(r'^[A-Za-z_][\w]*$', s):
            if cur is not None:
                result[cur] = '\n'.join(buf)
            cur = s
            buf = []
        else:
            if cur is not None:
                buf.append(raw)
    if cur is not None:
        result[cur] = '\n'.join(buf)
    return result


def parse_llnl(entries):
    """Map LLNL_AQUEOUS_MODEL_PARAMETERS keys to numeric tables such as temperatures/dh_a/dh_b/bdot/co2_coefs."""
    result = {}
    cur = None
    buf = []
    for raw in entries:
        s = raw.split('#')[0].strip()
        if not s:
            continue
        tokens = s.split()
        if re.fullmatch(r"-[A-Za-z_]\w*", tokens[0]):
            if cur is not None:
                result[cur] = buf
            cur = tokens[0][1:].lower()
            buf = []
            tokens = tokens[1:]
        if cur is not None:
            buf.extend(map(float, tokens))
    if cur is not None:
        result[cur] = buf
    return {k: v for k, v in result.items() if v}


def parse_gas_phase(entries):
    """Preserve the original GAS_PHASE records. This block is uncommon in the databases."""
    result = []
    for e in collect_entries(entries, 'header'):
        raw = e['raw']
        if raw.startswith('#'):
            continue
        name = raw.split()[0]
        entry = {'name': name, 'raw': raw}
        for a in e['attrs']:
            for key, fld in (('T_c', 'T_c'), ('P_c', 'P_c'), ('omega', 'Omega')):
                m = re.search(r'-?%s\s+([-\d.eE+]+)' % key, a, re.IGNORECASE)
                if m:
                    entry[fld] = float(m.group(1))
        result.append(entry)
    return result


def convert(dat_path, out_path, db_name):
    blocks = parse_blocks(dat_path)
    master = parse_master_species(blocks.get('SOLUTION_MASTER_SPECIES', []))
    species = parse_species(blocks.get('SOLUTION_SPECIES', []), db_name)
    phases = parse_phases(blocks.get('PHASES', []), db_name)
    pitzer = parse_pitzer(blocks.get('PITZER', []))
    exch_master = parse_master_species_generic(blocks.get('EXCHANGE_MASTER_SPECIES', []), 'X')
    surf_master = parse_master_species_generic(blocks.get('SURFACE_MASTER_SPECIES', []), 'S')
    exch_species = parse_species(blocks.get('EXCHANGE_SPECIES', []), db_name)
    surf_species = parse_species(blocks.get('SURFACE_SPECIES', []), db_name)
    master += exch_master + surf_master
    species += exch_species + surf_species
    rates = parse_rates(blocks.get('RATES', []))
    named = parse_named_expressions(blocks.get('NAMED_EXPRESSIONS', []))
    llnl = parse_llnl(blocks.get('LLNL_AQUEOUS_MODEL_PARAMETERS', []))
    gas = parse_gas_phase(blocks.get('GAS_PHASE', []))

    db = {
        'schema_version': '0.2',
        'name': db_name,
        'source_file': os.path.basename(dat_path),
        'conventions': ['logK 25C', 'delta_h kJ', 'activity debye_huckel', 'Vm raw coeffs + units'],
        'master_species': master,
        'species': species,
        'phases': phases,
        'pitzer_params': pitzer,
        'rates': rates,
        'named_expressions': named,
        'llnl': llnl,
        'gas_phase': gas,
    }
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(db, f, indent=1, ensure_ascii=False)
    return len(master), len(species), len(phases), len(rates), len(llnl)


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', help='source PHREEQC .dat file')
    parser.add_argument('output', nargs='?', help='destination JSON file')
    parser.add_argument('name', nargs='?', default='phreeqc', help='database name')
    args = parser.parse_args()
    output = args.output or os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        'database', f'{args.name}_new.json'
    )
    nm, ns, np_, nr, nl = convert(args.input, output, args.name)
    print(f"{args.name}: {nm} masters, {ns} species, {np_} phases, {nr} rates, {nl} llnl tables -> {output}")
