import duckdb as db
print(db.__version__)
db.sql("""create table mapping as select family,any_primary_fam,EQ_member_route_fams from read_csv_auto('../../../analysis/sorting_draft/results/gspa/gspa_mapping_families_ge20sp.tsv.gz',delim='\t') join 'panel.tsv' using(family)""")
print(db.sql("select count(*),count(any_primary_fam),count(EQ_member_route_fams) from mapping").fetchall())
print(db.sql("select count(*), count(distinct fam_id) from '../P015/f.parquet'").fetchall())
db.sql("""copy (from mapping left join '../P015/f.parquet' on any_primary_fam=fam_id) to 'atlas.tsv' (header,delimiter '\t')""")
print(db.sql("""with ids as (select family,unnest(string_split(EQ_member_route_fams,',')) fam_id from mapping union select family,any_primary_fam from mapping where any_primary_fam is not null) select count(distinct family),count(distinct ids.fam_id),count(fused_t1_fam) from ids left join '../P015/f.parquet' using(fam_id)""").fetchall())
