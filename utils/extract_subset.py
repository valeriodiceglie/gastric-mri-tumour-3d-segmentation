#!/usr/bin/env python3
"""
extract_subset.py  Extract a subset of patients and sequences from the archive.
Copies only the requested files, with normalised names:
   data/<split>/<patient>/<SEQUENCE>_img.nii.gz   and   <SEQUENCE>_seg.nii.gz
Also writes manifest/<split>_cases.csv with the relative paths (read by MATLAB).
Files already copied are skipped, so the script can be re-run until it completes.
Usage: python extract_subset.py <GCM2025.zip> <project_folder> <split> <comma,separated,sequences> [split_file column first last]
Example: python extract_subset.py ../GCM2025.zip . dev V,T2_FS,ADC manifest/split_final.csv split_final
Test set (474 patients) in blocks:
         python extract_subset.py ../GCM2025.zip . test V manifest/split_final.csv split_final 0 120
"""
import sys, os, zipfile, pandas as pd
ZIP, PROJ, SPLIT, MODS = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(',')
m = pd.read_csv(f'{PROJ}/manifest/manifest_modalities.csv', dtype={'patient_id': str})
SFILE = sys.argv[5] if len(sys.argv) > 5 else f'{PROJ}/manifest/split.csv'
SCOL = sys.argv[6] if len(sys.argv) > 6 else 'split'
s = pd.read_csv(SFILE if SFILE.startswith('/') or SFILE.startswith('.') else f'{PROJ}/{SFILE}', dtype={'patient_id': str})
ids = sorted(s[s[SCOL] == SPLIT].patient_id.tolist())
ALL_IDS = ids
if len(sys.argv) > 8: ids = ids[int(sys.argv[7]):int(sys.argv[8])]
sel = m[m.patient_id.isin(ids) & m.modality.isin(MODS)]
assert (sel.status == 'ok').all(), 'ci sono modalita\' non regolari nel sottoinsieme'
zf = zipfile.ZipFile(ZIP); rows = []; tot = 0
for r in sel.itertuples():
    d = f'{PROJ}/data/{SPLIT}/{r.patient_id}'; os.makedirs(d, exist_ok=True)
    for kind, member in (('img', r.zip_img), ('seg', r.zip_seg)):
        dst = f'{d}/{r.modality}_{kind}.nii.gz'
        if not os.path.exists(dst) or os.path.getsize(dst) != zf.getinfo(member).file_size:
            data = zf.read(member); open(dst, 'wb').write(data)
        tot += os.path.getsize(dst)
    rows.append(dict(patient_id=r.patient_id, modality=r.modality,
                     img=f'data/{SPLIT}/{r.patient_id}/{r.modality}_img.nii.gz',
                     seg=f'data/{SPLIT}/{r.patient_id}/{r.modality}_seg.nii.gz'))
# the case list always holds every patient of the split, even when extracting in blocks
c = pd.DataFrame([dict(patient_id=p, modality=mo, img=f'data/{SPLIT}/{p}/{mo}_img.nii.gz', seg=f'data/{SPLIT}/{p}/{mo}_seg.nii.gz')
                  for p in ALL_IDS for mo in MODS]).sort_values(['patient_id', 'modality'])
c.to_csv(f'{PROJ}/manifest/{SPLIT}_cases.csv', index=False)
print(f'{len(ids)} pazienti, {len(rows)} coppie volume+maschera, {tot/1e6:.0f} MB in data/{SPLIT}/')
