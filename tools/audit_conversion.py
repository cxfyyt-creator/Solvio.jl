#!/usr/bin/env python3
"""audit_conversion.py - 数据库转写完整性审计。

对比 .dat 源文件中的属性关键词与转换后 JSON 实际消费的字段，
把"转换丢了什么"暴露为差集。用法:
    python audit_conversion.py <dat_path> <json_path> [--verbose]

检查维度：
1. 每块（SOLUTION_SPECIES/PHASES/EXCHANGE_SPECIES/SURFACE_SPECIES/RATES/PITZER/
   LLNL_AQUEOUS_MODEL_PARAMETERS/NAMED_EXPRESSIONS/GAS_PHASE）的属性关键词出现次数
2. JSON 中对应字段的条目数
3. 输出差集（.dat 有而 JSON 没有的）

判定规则：某属性在 .dat 出现 N 次，JSON 对应字段条目数应 >= N（物种属性按条目记，
同一条目多值只算一次）。差集为空 = 完整；否则列出缺失项。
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

# 属性关键词 → (目标块, JSON 字段名列表, 计数方式 per_entry)
# gamma 对 llnl 库特殊：-llnl_gamma 值同时充当 DH a0（activity 字段由旧版混合行为填充），
# 满足条件 = activity 或 llnl_gamma 任一存在。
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

# 需要负向断言避免串扰的键（-CO2_llnl_gamma 不应计入 llnl_gamma；llnl_gamma 不应计入 gamma）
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
    """统计块内出现属性 key 的条目数（按条目计一次，与 JSON 字段计数同口径）。
    条目分隔：含 '=' 的行（rxn 块）或非缩进行（header 块）。
    key 带负向断言时避免子串串扰（如 llnl_gamma 不匹配 CO2_llnl_gamma）。"""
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
    """统计 JSON 里字段覆盖的条目数。fields 可以是单个字符串或列表（任一命中即算）。
    field 支持点路径（pr_eos.T_c）。0 值/False 也算"字段存在"（只排除 None/空容器）。"""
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

    print(f"=== 审计: {os.path.basename(dat_path)} -> {os.path.basename(json_path)} ===")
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
        print(f"  [{status:7s}] {key:24s} .dat条目={dat_n:5d}  JSON字段={json_n:5d}")

    # 特殊块检查：RATES / LLNL / NAMED_EXPRESSIONS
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
    print(f"  [{'OK' if ok_rates else 'MISSING':7s}] RATES              .dat定义={len(rn):5d}  JSON={n_rates_json:5d}")
    if not ok_rates:
        issues.append(('RATES', len(rn), n_rates_json))
    if 'LLNL_AQUEOUS_MODEL_PARAMETERS' in blocks and not n_llnl:
        issues.append(('LLNL_AQUEOUS_MODEL_PARAMETERS', 1, 0))
        print("  [MISSING] LLNL_AQUEOUS_MODEL_PARAMETERS 块存在但 JSON 无 llnl 表")
    if 'NAMED_EXPRESSIONS' in blocks and not n_named:
        issues.append(('NAMED_EXPRESSIONS', 1, 0))
        print("  [MISSING] NAMED_EXPRESSIONS 块存在但 JSON 无 named_expressions")

    print()
    if issues:
        print("❌ 存在丢失项:")
        for key, dn, jn in issues:
            print(f"   - {key}: .dat={dn} vs JSON={jn}")
        return 1
    print("✅ 差集为空：.dat 属性与 JSON 消费字段一致")
    return 0


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(audit(sys.argv[1], sys.argv[2], verbose='--verbose' in sys.argv))
