import csv
import json
from pathlib import Path

root = Path(__file__).resolve().parent
rows = []
for label in ['0p2','1','2','3','4','5']:
    base = root / f'cnt_10_10_NaCl_{label}M_periodic_8nm'
    setup = json.loads((base/'setup.json').read_text())
    n = setup['NaCl_pairs']
    path = base/'NVT_pme09/analysis/summary.json'
    data = json.loads(path.read_text()) if path.exists() else {}
    if data and (data['checked_frames'] != 5001 or data['descriptive_analysis_window_ns'] != [0,10]
                 or data['NaCl_pairs_loaded'] != n or data['logged_rcoulomb_nm'] != 0.9
                 or data['nominal_reference_NaCl'] != setup['nominal_reference_NaCl']):
        raise ValueError(path)
    for species, key, suffix in [('water','Cw','_water'),('Na','C',''),('Cl','C',''),('salt','Csalt','_salt')]:
        ion = species in ('Na','Cl')
        d = data['ions'][species] if data and ion else data
        prefix = 'exploratory_' if ion else ''
        values = [None]*6
        if data:
            values[:3] = [d['central_4nm_'+key+'_M'], d['central_4nm_'+key+'_over_old_bulk'],
                          d['central_4nm_delta_theta'+suffix+'_nm']]
            if species != 'salt':
                values[3:] = [d[prefix+k] for k in ('Dz_1e-9_m2_s','Dz_block_SEM_1e-9_m2_s','Dz_over_old_bulk_Dxy')]
        rows.append([label.replace('p','.'),n,species,'complete' if data else 'awaiting_summary',
                     '' if species=='water' else ('exploratory' if n else 'no_ions_loaded'),*values])
with (root/'cnt10_six.csv').open('w',newline='') as f:
    writer = csv.writer(f)
    writer.writerow('nominal_M pairs species status ion_sampling central_4nm_C_M C_over_bulk deficit_nm Dz_1e-9_m2_s SEM_1e-9_m2_s Dz_over_bulk_Dxy'.split())
    writer.writerows(rows)
