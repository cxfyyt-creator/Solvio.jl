#!/usr/bin/env python3
"""dat2json.py v2 - 用官方 PHREEQC .dat 重建 GeoChem JSON 数据库（schema 0.2，完整无损）。

v2 相对 v1 的修复（2026-08 审计）：
1. 物种 `-Vm`（SUPCRT/Millero 偏摩尔体积参数）不再丢弃 —— 之前只转了相的 -Vm
2. 属性匹配大小写不敏感 —— llnl.dat 的 `-delta_H`（大写）之前全部丢失（1215 个相焓为 0）
3. RATES/BASIC 原始文本保留（phreeqc/wateq4f/llnl 的动力学表达式）
4. LLNL_AQUEOUS_MODEL_PARAMETERS 表（dh_a/dh_b/bdot/co2_coefs）保留
5. NAMED_EXPRESSIONS（-add_logk 引用的命名表达式）保留
6. 物种 `-no_check` / `-mole_balance` / `-alt_names` / `-llnl_gamma` / `-CO2_llnl_gamma` / `-add_logk` 保留
7. GAS_PHASE 块不再"切了不用"（保留原始条目）
8. phase `-Vm` 记录单位（cm3/mol 等）
9. dw / viscosity 继续保留（v1 已转，但 loader 未读 —— 见 types.jl/loader.jl v0.2 更新）

用法: python dat2json.py <input.dat> <output.json> <dbname>
配套完整性审计: python audit_conversion.py（对比 .dat 属性与 JSON 消费字段）
"""
import json, sys, re, os
sys.stdout.reconfigure(encoding='utf-8')
KCAL_TO_KJ = 4.184

# ========== 块识别 ==========
BLOCK_HEADERS = [
    'SOLUTION_MASTER_SPECIES', 'SOLUTION_SPECIES', 'PHASES',
    'EXCHANGE_MASTER_SPECIES', 'EXCHANGE_SPECIES',
    'SURFACE_MASTER_SPECIES', 'SURFACE_SPECIES', 'GAS_PHASE',
    'RATES', 'KINETICS', 'PITZER', 'LLNL_AQUEOUS_MODEL_PARAMETERS',
    'NAMED_EXPRESSIONS', 'KNOBS', 'SELECTED_OUTPUT', 'USER_GRAPH',
    'PRINT', 'END',
    # 下面两个块头此前未被识别，导致块内容泄漏到**上一个块**里，制造幻影条目：
    #   phreeqc.dat / pitzer.dat 的 GAS_BINARY_PARAMETERS 紧跟在 PHASES 之后，
    #   它的表头与 10 行交互参数被当成相，产生 10 个幻影相 `H2O(g)`
    #   （reaction = products = {H2O(g): 1.0}, log_k = 0）。
    #   Julia 侧 ph_dict[name] 后者覆盖前者，于是**真实的 H2O(g) 相被幻影相覆盖**：
    #   log_k 1.506 -> 0、T_c 647.3 -> 0、P_c 217.6 -> 0，PR EOS 参数全丢。
    #   MEAN_GAMMAS 同样紧跟 SURFACE_SPECIES，会污染表面物种表。
    # 这两个块目前**不被消费**（求解器尚未建模气体二元交互参数与平均活度系数），
    # 但必须被正确切分出去，否则污染相邻块。
    'GAS_BINARY_PARAMETERS', 'MEAN_GAMMAS',
]
# 这些块内嵌条目（'=' 或非缩进行分隔），其余为"表/原始文本"块
RXN_BLOCKS = ('SOLUTION_SPECIES', 'EXCHANGE_SPECIES', 'SURFACE_SPECIES')
HEADER_BLOCKS = ('PHASES', 'GAS_PHASE', 'KINETICS', 'RATES')
RAW_BLOCKS = ('RATES', 'KINETICS', 'NAMED_EXPRESSIONS')


def parse_blocks(dat_path):
    """把 .dat 切成顶层块。返回 {块名: [原始行]}（行保留原样，注释/空行也保留）。"""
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
    """把块条目切分为条目。
    split_by='rxn': 含'='的行=新条目（物种，兼容两种格式）
    split_by='header': 非缩进行=新条目（相/master）
    注释里的 '=' 不误判（按 '#' 切分后再判断）。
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
                # 属性行去注释、去空白；保留原行以便正则提取
                cur['attrs'].append(raw.split('#')[0].strip())
    if cur is not None:
        result.append(cur)
    return result


def parse_formula(formula):
    """化学式 -> 元素字典。

    水合表示（``CaSO4:2H2O``、``MgSO4·7H2O``）按**加法**合并各段，
    每段可有前导乘法系数（``2H2O`` = 2 个 H2O）。

    R4.2 修复：旧实现 ``.replace(':', '')`` 把 ``CaSO4:2H2O`` 变成
    ``CaSO42H2O``，于是 ``O42`` 被当成下标、2 mol 结晶水被静默并入 O，
    与 Julia 侧 ``_phase_elements`` 的结果不一致（那才是守恒账本的来源）。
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
    """解析 'A + B = C + D' -> (reactants 有序列表 [(名, 系数)], products 字典)。

    **顺序必须保留**：PHREEQC 约定左端**第一个**反应物是该相自身的化学式，
    剔除它必须按位置、不能按名字——因为气相/固相的化学式可以与某个水溶物种
    同名（如 ``CO2(g)`` 的反应写作 ``CO2 = CO2``，左边是气体、右边是水溶 CO2）。
    按名字剔除会把两者一起抵消，得到退化的零化学计量。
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
    """解析 'A + B = C + D' -> (reactants, products)。（保留原有接口）"""
    ordered, prod = parse_rxn_ordered(raw)
    return {nm: c for nm, c in ordered}, prod


def aqueous_stoich(reactants_ordered, products):
    """净化学计量 nu_i = products_i − reactants_i（**不含相自身**）。

    相自身 = ``reactants_ordered[0]``，按位置剔除。见 ``parse_rxn_ordered`` 的说明。
    这是 IAP/SI、PP Jacobian 与温压反应体积的**唯一权威来源**；
    Julia 侧不得再从无序 ``Dict`` 重新推导。
    """
    nu = {}
    for nm, coef in products.items():
        nu[nm] = nu.get(nm, 0.0) + coef
    for nm, coef in reactants_ordered[1:]:
        nu[nm] = nu.get(nm, 0.0) - coef
    return {nm: value for nm, value in nu.items() if abs(value) > 1e-15}


# ========== 属性提取（全部大小写不敏感） ==========

def _find_attr(attrs, key):
    """找 -key 或 key 的属性行（大小写不敏感）。返回整行或 None。"""
    k = key.lower()
    for a in attrs:
        m = re.match(r'-?\s*([A-Za-z_0-9]+)', a)
        if m and m.group(1).lower() == k:
            return a
    return None


def attr_num(attrs, key):
    """-key <num> -> float（兼容无 - 前缀的 wateq4f 风格）"""
    for a in attrs:
        m = re.search(r'-?%s\s+([-\d.eE+]+)' % key, a, re.IGNORECASE)
        if m:
            return float(m.group(1))
    return None


def attr_dh(attrs):
    """-delta_h <num> [kcal|kJ|cal|J] -> kJ/mol（大小写不敏感，修 llnl 的 -delta_H 丢失）"""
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
            return v * KCAL_TO_KJ  # PHREEQC 默认 kcal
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
    """-Vm <coeffs...> [unit] -> (coeffs, unit)。单位: cm3/mol(默认)/dm3/mol/m3/mol/J/bar/mol。
    单位含数字（cm3/mol）但必须含字母，否则无单位的系数列表末尾数字会被误吞为"单位"
    （如 -Vm ... -6.12e-3 1 的末位 1）。两步：先试带单位，失败则整体当系数。"""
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
    """布尔属性（-no_check 等）"""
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
    """-add_logk <name> [coef] -> [{name, coef}]（可多个）"""
    out = []
    for a in attrs:
        m = re.search(r'-?add_logk\s+([A-Za-z_][\w]*)(?:\s+([-\d.eE+]+))?', a, re.IGNORECASE)
        if m:
            out.append({'name': m.group(1), 'coef': float(m.group(2)) if m.group(2) else 1.0})
    return out or None


def attr_single(attrs, key):
    """-key <num> -> float（-llnl_gamma / -CO2_llnl_gamma）"""
    return attr_num(attrs, key)


# ========== 各块解析器 ==========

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
        # PHREEQC 定义的是 "=" 右边的物种（产物）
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
        # -CO2_llnl_gamma 是布尔标志（无值，标记 CO2 相关半反应的 gamma 处理）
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
        # 相反应身份：PHREEQC 约定"左端第一个反应物就是该相的化学式"。
        # 已对 4 个数据库共 1694 个相逐一核实：首反应物系数恒为 1，
        # 唯一"看起来像水溶液物种"的 H2O 恰好就是 H2O(g) / Ice 的正确化学式。
        # 写成**显式字段**是为了让下游（尤其是 Julia 的无序 Dict）不必再靠迭代顺序猜。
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
            # 净化学计量（已剔除相自身）。IAP/SI、PP Jacobian 与温压反应体积
            # 共用这一份数据，避免三处各自从无序 Dict 重新推导而分叉。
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
        # PR EOS 气相参数（ref: gases.cpp:382-406）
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
    """解析 PITZER 块。格式: -TYPE 后跟多行 '物种A 物种B [物种C] a0 a1 ... a5'。
    类型: b0 b1 b2 c0 theta lambda zeta psi macinnes redox pe alphas mu eta etheta use_etheta aphi"""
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
    """RATES 块 -> {相名: 原始 BASIC 文本}（含注释与缩进，供未来解释器使用）。
    条目名 = 非缩进、非注释、非 '-' 开头、不含 '='、不以数字开头的行。
    注意：BASIC 编号行（'1 REM ...'、'10 dif_temp = ...'）在 .dat 里通常不缩进，
    必须排除（不以数字开头 + 不含 '='）。"""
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
    """NAMED_EXPRESSIONS 块 -> {名称: 原始块文本}。
    条目名在 .dat 里可能缩进（'\tLog_K_O2'），判据改为：去空白后是标识符
    （字母/下划线开头、无 '-'、无 '='），属性行以 '-' 开头。"""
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
    """LLNL_AQUEOUS_MODEL_PARAMETERS -> {key: [数值表]}（temperatures/dh_a/dh_b/bdot/co2_coefs 等）"""
    result = {}
    cur = None
    buf = []
    for raw in entries:
        s = raw.split('#')[0].strip()
        if not s:
            continue
        if s.startswith('-'):
            if cur is not None:
                result[cur] = buf
            cur = s[1:].strip().lower()
            buf = []
        else:
            for t in s.split():
                try:
                    buf.append(float(t))
                except ValueError:
                    pass
    if cur is not None:
        result[cur] = buf
    return {k: v for k, v in result.items() if v}


def parse_gas_phase(entries):
    """GAS_PHASE 块（数据库内少见）-> 原始条目保留"""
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
