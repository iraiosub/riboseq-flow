#!/usr/bin/env python3
"""Isolated numeric-fixture prototypes for the backend ablation benchmarks.

These reproduce the flat-counter and external-sort experiments, not the pipeline.
Input is the seven-column compact TSV emitted by the first-pass R reader.
Use the production helper for QNAME UPSERT plus bounded signature caching.
"""
import csv,sqlite3,os,locale,time,json,sys,subprocess,itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from riboseq_qc_tables import number, Counts


def open_db(root):
    os.environ['SQLITE_TMPDIR']=str(root)
    db=sqlite3.connect(str(root/'db.sqlite'))
    for q in ['PRAGMA journal_mode=OFF','PRAGMA synchronous=OFF','PRAGMA temp_store=FILE','PRAGMA cache_size=-16384','PRAGMA mmap_size=0','PRAGMA threads=2']:
        db.execute(q)
    return db


def tsv_rows(path):
    with open(path,newline='') as f:
        for row in csv.reader(f,delimiter='\t'):
            yield (row[0],*(number(v) for v in row[1:6]),row[6])


class Aggregator:
    def __init__(self,db,limit=100000):
        self.db=db;self.limit=limit;self.maps=[{} for _ in range(5)];self.spilled=False;self.groups=0
    def flush(self):
        if not self.spilled:
            self.db.execute('CREATE TABLE counts (t INTEGER,k1,k2,n INTEGER,ord INTEGER,PRIMARY KEY(t,k1,k2)) WITHOUT ROWID')
            self.spilled=True
        for t,d in enumerate(self.maps):
            self.db.executemany('INSERT INTO counts VALUES (?,?,?,?,?) ON CONFLICT(t,k1,k2) DO UPDATE SET n=n+excluded.n,ord=MIN(ord,excluded.ord)',
              ((t,'NA' if k[0] is None else k[0],'NA' if k[1] is None else k[1],v[0],v[1]) for k,v in d.items()))
            d.clear()
        self.groups=0
    def add(self,rows):
        maps=self.maps
        for ordinal,(rl,ds,de,frame,region) in enumerate(rows):
            keys=((frame,rl),(rl,ds),(rl,de),(rl,''),(region,''))
            for d,key in zip(maps,keys):
                entry=d.get(key)
                if entry is None:
                    d[key]=[1,ordinal];self.groups+=1
                else:entry[0]+=1
            if self.groups>=self.limit:self.flush()
    def write(self,root):
        if self.spilled:self.flush()
        names=['frame','start_dist','end_dist','length','region']
        headers=[('frame','read_length','n'),('rl','distance_from_start','n'),('rl','distance_from_end','n'),('rl','number_of_reads'),('region','region_counts')]
        for t,name in enumerate(names):
            if self.spilled:
                order='ord' if t<3 else "k1='NA',k1"
                rows=self.db.execute('SELECT k1,k2,n FROM counts WHERE t=? ORDER BY '+order,(t,))
                rows=((None if a=='NA' else a,None if b=='NA' else b,n) for a,b,n in rows)
            else:
                items=self.maps[t].items()
                if t>=3:items=sorted(items,key=lambda x:(x[0][0] is None,x[0][0]))
                rows=((k[0],k[1],v[0]) for k,v in items)
            with open(root/(name+'.tsv'),'w',newline='') as f:
                w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(headers[t])
                w.writerows((a,b,n) if t<3 else (a,n) for a,b,n in rows)


def reduce(path,root,algorithm='append',source=None,limit=100000):
    root=Path(root);root.mkdir(exist_ok=True,parents=True);db=open_db(root);times={};start=time.perf_counter()
    source=tsv_rows(path) if source is None else source
    if algorithm=='append':
        db.execute('CREATE TABLE reads(qname TEXT,cds NUMERIC,rl INTEGER,ds NUMERIC,de NUMERIC,frame NUMERIC,region TEXT)')
        db.executemany('INSERT INTO reads VALUES (?,?,?,?,?,?,?)',source);db.commit()
        times['ingest']=time.perf_counter()-start;start=time.perf_counter()
        db.execute('CREATE INDEX read_idx ON reads(qname,cds DESC)')
        times['index']=time.perf_counter()-start;start=time.perf_counter()
        rows=db.execute('''SELECT rl,ds,de,frame,region FROM (SELECT qname,COUNT(*) copies FROM reads GROUP BY qname) names
          JOIN reads r ON r.rowid=(SELECT c.rowid FROM reads c WHERE c.qname=names.qname ORDER BY c.cds DESC,c.rowid LIMIT 1)
          ORDER BY copies>1,CASE WHEN copies=1 THEN r.rowid END,CASE WHEN copies>1 THEN r.qname END''')
        times['dedup_query_setup']=time.perf_counter()-start
    elif algorithm=='upsert':
        db.execute('CREATE TABLE best(qname TEXT PRIMARY KEY,cds NUMERIC,rl INTEGER,ds NUMERIC,de NUMERIC,frame NUMERIC,region TEXT,copies INTEGER,first INTEGER) WITHOUT ROWID')
        better='((best.cds IS NULL AND excluded.cds IS NOT NULL) OR excluded.cds>best.cds)'
        assignments=','.join('{0}=CASE WHEN {1} THEN excluded.{0} ELSE best.{0} END'.format(f,better) for f in ['cds','rl','ds','de','frame','region'])
        sql='INSERT INTO best VALUES (?,?,?,?,?,?,?,1,?) ON CONFLICT(qname) DO UPDATE SET copies=best.copies+1,'+assignments
        db.executemany(sql,((*row,ordinal) for ordinal,row in enumerate(source)));db.commit()
        times['ingest_upsert']=time.perf_counter()-start;start=time.perf_counter()
        rows=db.execute('''SELECT rl,ds,de,frame,region FROM best ORDER BY copies>1,CASE WHEN copies=1 THEN first END,CASE WHEN copies>1 THEN qname END''')
        times['dedup_query_setup']=time.perf_counter()-start
    start=time.perf_counter();agg=Aggregator(db,limit);agg.add(rows);agg.write(root);db.commit()
    times['aggregate']=time.perf_counter()-start;db.close();print(json.dumps(times),flush=True)



def grouped(path,root):
 root=Path(root);root.mkdir(exist_ok=True,parents=True);times={};start=time.perf_counter()
 a=root/'by-name-input.tsv';b=root/'by-name.tsv';c=root/'selected.tsv';d=root/'ordered.tsv'
 with open(path,newline='') as src,open(a,'w') as out:
  for ordinal,row in enumerate(csv.reader(src,delimiter='\t')):
   # QNAMEs cannot contain tabs/newlines. CSV quotes are removed before sorting.
   out.write('{}\t{}\t{}\n'.format(row[0],ordinal,'\t'.join(row[1:])))
 times['prepare_sort']=time.perf_counter()-start;start=time.perf_counter()
 env=dict(os.environ,LC_ALL='C')
 with open(b,'w') as out:subprocess.run(['sort','-S','16M','-T',str(root),'-t','\t','-k1,1','-k2,2n',str(a)],stdout=out,env=env,check=True)
 times['sort_names']=time.perf_counter()-start;start=time.perf_counter()
 with open(b) as src,open(c,'w') as out:
  parsed=(line.rstrip('\n').split('\t') for line in src)
  for name,rows in itertools.groupby(parsed,key=lambda row:row[0]):
   count=0;best=None;cds=None
   for row in rows:
    count+=1;x=number(row[2])
    if best is None or (x is not None and (cds is None or x>cds)):
     best=row;cds=x
   out.write('{}\t{}\t{}\t{}\n'.format(int(count>1),best[1] if count==1 else '0',name if count>1 else '_','\t'.join(best[3:])))
 times['group_select']=time.perf_counter()-start;start=time.perf_counter()
 with open(d,'w') as out:subprocess.run(['sort','-S','16M','-T',str(root),'-t','\t','-k1,1n','-k2,2n','-k3,3',str(c)],stdout=out,env=env,check=True)
 times['restore_order']=time.perf_counter()-start;start=time.perf_counter()
 db=open_db(root);counts=Counts(db)
 with open(d) as src:counts.consume((line.rstrip('\n').split('\t',3)[3].encode(),) for line in src)
 counts.write(root);db.close();times['aggregate']=time.perf_counter()-start
 print(json.dumps(times),flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("append", "upsert", "grouped"))
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args()
    if args.mode == "grouped": grouped(args.input, args.output)
    else: reduce(args.input, args.output, args.mode)
