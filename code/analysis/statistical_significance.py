
import pandas as pd
import itertools
from scipy.stats import friedmanchisquare, wilcoxon
from statsmodels.stats.multitest import multipletests

factors = pd.read_csv('data (different_factors).csv')
anno = pd.read_csv('data (different_anno_methods).csv')

rows = []

def add_row(section, comparison, unit, test, n, stat_name, stat, p, correction, p_adj, significant, notes):
    rows.append({
        'section': section,
        'comparison': comparison,
        'analysis_unit': unit,
        'test': test,
        'n_pairs_or_blocks': n,
        stat_name: stat,
        'p_raw': p,
        'multiple_testing_correction': correction,
        'p_adjusted': p_adj,
        'significant_at_0_05': significant,
        'notes': notes
    })

# ---------- different_factors ----------
gene_ds = factors.groupby(['dataset', 'GeneNumber'])['gpt4_agreement'].mean().unstack().dropna()
res = friedmanchisquare(gene_ds[10], gene_ds[20], gene_ds[30])
add_row('different_factors', 'Gene number overall: 10 vs 20 vs 30', 'dataset', 'Friedman test',
        len(gene_ds), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None, res.pvalue < 0.05,
        'Complete-case datasets only')

pair_gene = []
for a, b in itertools.combinations([10, 20, 30], 2):
    tmp = gene_ds[[a, b]].dropna()
    r = wilcoxon(tmp[a], tmp[b])
    pair_gene.append((f'Gene number pairwise: {a} vs {b}', len(tmp), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in pair_gene], method='holm')
for (comp, n, w, p), pa in zip(pair_gene, padj):
    add_row('different_factors', comp, 'dataset', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, '')

test_ds = factors.groupby(['dataset', 'DifferentialTest'])['gpt4_agreement'].mean().unstack()[['Wilcoxon test', 't-test']].dropna()
r = wilcoxon(test_ds['Wilcoxon test'], test_ds['t-test'])
add_row('different_factors', 'Differential test: Wilcoxon vs t-test', 'dataset', 'Wilcoxon signed-rank',
        len(test_ds), 'W', r.statistic, r.pvalue, 'not applied', None, r.pvalue < 0.05, '')

prompt_ds = factors.groupby(['dataset', 'PromptStrategy'])['gpt4_agreement'].mean().unstack().dropna()
prompt_cols = list(prompt_ds.columns)
res = friedmanchisquare(*[prompt_ds[c] for c in prompt_cols])
add_row('different_factors', 'Prompt strategy overall: 5 strategies', 'dataset', 'Friedman test',
        len(prompt_ds), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None, res.pvalue < 0.05,
        'Complete-case datasets only')

pair_prompt = []
for a, b in itertools.combinations(prompt_cols, 2):
    r = wilcoxon(prompt_ds[a], prompt_ds[b])
    pair_prompt.append((f'Prompt pairwise: {a} vs {b}', len(prompt_ds), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in pair_prompt], method='holm')
for (comp, n, w, p), pa in zip(pair_prompt, padj):
    add_row('different_factors', comp, 'dataset', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, '')

# ---------- sensitivity analysis ----------
gene_t = factors.groupby(['dataset', 'tissue', 'GeneNumber'])['gpt4_agreement'].mean().unstack().dropna()
res = friedmanchisquare(gene_t[10], gene_t[20], gene_t[30])
add_row('sensitivity_analysis', 'Gene number overall: 10 vs 20 vs 30', 'dataset+tissue', 'Friedman test',
        len(gene_t), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None, res.pvalue < 0.05,
        'Sensitivity analysis; tissues within dataset are not fully independent')

pair_gene_t = []
for a, b in itertools.combinations([10, 20, 30], 2):
    tmp = gene_t[[a, b]].dropna()
    r = wilcoxon(tmp[a], tmp[b])
    pair_gene_t.append((f'Gene number pairwise: {a} vs {b}', len(tmp), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in pair_gene_t], method='holm')
for (comp, n, w, p), pa in zip(pair_gene_t, padj):
    add_row('sensitivity_analysis', comp, 'dataset+tissue', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, 'Sensitivity analysis')

test_t = factors.groupby(['dataset', 'tissue', 'DifferentialTest'])['gpt4_agreement'].mean().unstack()[['Wilcoxon test', 't-test']].dropna()
r = wilcoxon(test_t['Wilcoxon test'], test_t['t-test'])
add_row('sensitivity_analysis', 'Differential test: Wilcoxon vs t-test', 'dataset+tissue', 'Wilcoxon signed-rank',
        len(test_t), 'W', r.statistic, r.pvalue, 'not applied', None, r.pvalue < 0.05, 'Sensitivity analysis')

prompt_t = factors.groupby(['dataset', 'tissue', 'PromptStrategy'])['gpt4_agreement'].mean().unstack().dropna()
prompt_cols = list(prompt_t.columns)
res = friedmanchisquare(*[prompt_t[c] for c in prompt_cols])
add_row('sensitivity_analysis', 'Prompt strategy overall: 5 strategies', 'dataset+tissue', 'Friedman test',
        len(prompt_t), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None, res.pvalue < 0.05,
        'Sensitivity analysis')

pair_prompt_t = []
for a, b in itertools.combinations(prompt_cols, 2):
    r = wilcoxon(prompt_t[a], prompt_t[b])
    pair_prompt_t.append((f'Prompt pairwise: {a} vs {b}', len(prompt_t), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in pair_prompt_t], method='holm')
for (comp, n, w, p), pa in zip(pair_prompt_t, padj):
    add_row('sensitivity_analysis', comp, 'dataset+tissue', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, 'Sensitivity analysis')

# ---------- different_anno_methods ----------
m4 = anno.groupby('dataset')[['gpt3.5_agreement', 'gpt4_agreement', 'gpt4o_agreement', 'gpt5_agreement']].mean().dropna()
res = friedmanchisquare(*[m4[c] for c in m4.columns])
add_row('different_anno_methods', 'GPT-series overall: GPT-3.5 vs GPT-4 vs GPT-4o vs GPT-5', 'dataset', 'Friedman test',
        len(m4), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None, res.pvalue < 0.05, '')

pairs = []
for a, b in itertools.combinations(m4.columns, 2):
    r = wilcoxon(m4[a], m4[b])
    pairs.append((f'GPT-series pairwise: {a} vs {b}', len(m4), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in pairs], method='holm')
for (comp, n, w, p), pa in zip(pairs, padj):
    add_row('different_anno_methods', comp, 'dataset', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, '')

m6 = anno.groupby('dataset')[['gpt3.5_agreement', 'gpt4_agreement', 'gpt4o_agreement', 'gpt5_agreement',
                              'SingleR_agreement', 'ScType_agreement']].mean().dropna()
res = friedmanchisquare(*[m6[c] for c in m6.columns])
add_row('different_anno_methods', 'All methods overall: GPT-3.5, GPT-4, GPT-4o, GPT-5, SingleR, ScType',
        'dataset', 'Friedman test', len(m6), 'Friedman_chi2', res.statistic, res.pvalue, 'not applied', None,
        res.pvalue < 0.05, 'Only datasets with complete values for all 6 methods')

spec = []
for a, b in [('gpt4_agreement', 'SingleR_agreement'),
             ('gpt4_agreement', 'ScType_agreement'),
             ('gpt4o_agreement', 'SingleR_agreement'),
             ('gpt4o_agreement', 'ScType_agreement'),
             ('gpt5_agreement', 'SingleR_agreement'),
             ('gpt5_agreement', 'ScType_agreement')]:
    tmp = anno.groupby('dataset')[[a, b]].mean().dropna()
    r = wilcoxon(tmp[a], tmp[b])
    spec.append((f'LLM vs conventional: {a} vs {b}', len(tmp), r.statistic, r.pvalue))
_, padj, _, _ = multipletests([x[3] for x in spec], method='holm')
for (comp, n, w, p), pa in zip(spec, padj):
    add_row('different_anno_methods', comp, 'dataset', 'Wilcoxon signed-rank',
            n, 'W', w, p, 'Holm', pa, pa < 0.05, '')

results = pd.DataFrame(rows)
results.to_csv('statistical_significance_results.csv', index=False)
print(results)
