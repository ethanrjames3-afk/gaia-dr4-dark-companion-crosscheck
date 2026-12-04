"""Lead: fetch DR4 RVS epoch RVs for the 16 validation targets, column-projected (bulk_projfetch.fetch_cols, HTTP range
reads), keeping only the target rows. Files come from results/dr4/a6/fetch_plan_val16.json (corroborate.py files-for).
Output: data/dr4/a6/rveps_val16/rveps_val16.parquet. Usage: python -E -P -u scripts/dr4/lead_val_rveps_fetch.py ROOT"""
import sys, os, json, concurrent.futures as cf
import pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc
root = os.path.abspath(sys.argv[1]); sys.path.insert(0, os.path.join(root, 'scripts', 'dr4'))
import bulk_projfetch as B
plan = json.load(open(os.path.join(root, 'results', 'dr4', 'a6', 'fetch_plan_val16.json')))
ids = [int(s) for s in plan['ids']]
rels = sorted({f['rel'] for v in plan['ids'].values() for f in v})
COLS = ['source_id', 'rv_validity_flag', 'radial_velocity', 'radial_velocity_error', 'obs_time_rv', 'rv_invalid_reason',
        'rv_assumed_sb2', 'radial_velocity_status', 'outlier_status', 'emission_lines']
def one(rel):
    t, size, nb = B.fetch_cols(B.BASE + plan['product'] + '/' + rel, COLS)
    return rel, t.filter(pc.is_in(t['source_id'], value_set=pa.array(ids, pa.int64()))), nb
out = os.path.join(root, 'data', 'dr4', 'a6', 'rveps_val16'); os.makedirs(out, exist_ok=True)
parts, tot = [], 0
with cf.ThreadPoolExecutor(4) as ex:
    for rel, t, nb in ex.map(one, rels):
        parts.append(t); tot += nb; print('%s rows %d (%.0f MB)' % (rel.split('/')[-1], t.num_rows, nb / 1e6), flush=True)
T = pa.concat_tables(parts); pq.write_table(T, os.path.join(out, 'rveps_val16.parquet'))
print('files %d, fetched %.2f GB, target rows %d' % (len(rels), tot / 1e9, T.num_rows))
c = T.group_by('source_id').aggregate([('source_id', 'count')]).to_pandas(); print(c.to_string(index=False))
