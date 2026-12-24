from analyze import rows,out
import csv,fcntl
lock=(out/'collect.lock').open('w')
fcntl.flock(lock,fcntl.LOCK_EX)
records=[]
for r in rows:
    d=out/('i'+r['i']+'_'+r['nominal_M'].replace('.','p')+'M')
    if not (d/'summary.csv').exists():continue
    with (d/'summary.csv').open() as f:
        reader=csv.DictReader(f)
        row=[r['i'],r['nominal_M'],r['pairs']]
        for x in reader:row.extend([x['mean_10_20ps'],x['SEM']])
        assert len(row)==(11 if int(r['pairs']) else 5)
        records.append(row+['']*(11-len(row)))
with (out/'results.tmp').open('w') as f:
    w=csv.writer(f)
    w.writerow(['i','nominal_M','pairs','Dw','SEM_w','DNa','SEM_Na','DCl','SEM_Cl','sigma_S_m','SEM_sigma'])
    w.writerows(records)
(out/'results.tmp').replace(out/'results.csv')
print(len(records),'of 18 complete',flush=True)
if len(records)==18:
    import figures
