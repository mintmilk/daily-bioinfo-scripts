import re
import os
import glob
import csv

def get_lc_date(path_part):
    """Extracts YYYYMMDD... from LC-P string."""
    # e.g. LC-P20241211048
    m = re.search(r'LC-P(\d+)', path_part)
    if m:
        return int(m.group(1))
    return 0

def parse_sample_name(name):
    # format: ID_STRAIN_AGE_REP or similar
    # e.g. LXD9_QX_66_1
    parts = name.split('_')
    if len(parts) >= 4:
        # Standard: ID, Strain, Age, Rep
        sample_id = parts[0]
        try:
            age = int(parts[2])
        except ValueError:
            age = None
        return sample_id, age
    if len(parts) == 3:
        # Maybe ID_STRAIN_AGE or ID_AGE_REP?
        # DW1_QX_30 -> ID=DW1, Age=30
        if parts[1] == 'QX':
            try:
                age = int(parts[2])
            except ValueError:
                age = None
            return parts[0], age
    return name, None

def parse_directory_name(dirname):
    # 1. LH_72_27 -> ID=LH27, Age=72
    m1 = re.match(r'^([A-Za-z]+)_(\d+)_(\d+)$', dirname)
    if m1:
        return f"{m1.group(1)}{m1.group(3)}", int(m1.group(2))
    
    # 2. DW18_QX_30 -> ID=DW18, Age=30
    m2 = re.match(r'^([A-Za-z]+\d+)_QX_(\d+)$', dirname)
    if m2:
        return m2.group(1), int(m2.group(2))

    # 3. LXD9_66 -> ID=LXD9, Age=66
    m3 = re.match(r'^([A-Za-z]+\d+)_(\d+)$', dirname)
    if m3:
        return m3.group(1), int(m3.group(2))
    
    # 4. CH_1 -> ID=CH1, Age=None
    m4 = re.match(r'^([A-Za-z]+)_(\d+)$', dirname)
    if m4:
        return f"{m4.group(1)}{m4.group(2)}", None
    
    # 5. LXD9 -> ID=LXD9, Age=None
    m5 = re.match(r'^([A-Za-z]+\d+)$', dirname)
    if m5:
        return m5.group(1), None
        
    return None, None

def find_r1_r2(dir_path):
    # Look for *R1*.fastq.gz and *R2*.fastq.gz
    # Or _1.fq.gz, _2.fq.gz
    try:
        files = os.listdir(dir_path)
    except FileNotFoundError:
        return None, None

    r1 = None
    r2 = None
    
    # Sort files to ensure consistent picking if multiple
    files.sort()
    
    for f in files:
        if f.endswith('.fastq.gz') or f.endswith('.fq.gz'):
            if 'R1' in f or '_1.' in f:
                r1 = os.path.join(dir_path, f)
            elif 'R2' in f or '_2.' in f:
                r2 = os.path.join(dir_path, f)
    
    return r1, r2

# --- Main Logic ---

available_dirs = {}
duplicates_log = []
root_dir = 'chicken_GTEX_GENOME'

# Walk max depth 3 to find Data directories
for root, dirs, files in os.walk(root_dir):
    depth = root[len(root_dir):].count(os.sep)
    if depth > 3:
        continue
        
    parent_dir = os.path.dirname(root)
    parent_name = os.path.basename(parent_dir)
    
    if parent_name.startswith('LC-P'):
        lc_date = get_lc_date(parent_name)
        
        for d in dirs:
            full_path = os.path.join(root, d)
            
            parsed_id, parsed_age = parse_directory_name(d)
            if parsed_id:
                if d in available_dirs:
                    old_entry = available_dirs[d]
                    if lc_date > old_entry['date']:
                        # Update to newer
                        duplicates_log.append(f"UPDATED: {d} | Old: {old_entry['date']} ({old_entry['path']}) -> New: {lc_date} ({full_path})")
                        available_dirs[d] = {
                            'path': full_path,
                            'date': lc_date,
                            'id': parsed_id,
                            'age': parsed_age,
                            'basename': d
                        }
                    elif lc_date < old_entry['date']:
                        # Old is newer
                        duplicates_log.append(f"IGNORED OLDER: {d} | Kept: {old_entry['date']} ({old_entry['path']}) vs Ignored: {lc_date} ({full_path})")
                    else:
                        # Same date
                        duplicates_log.append(f"DUPLICATE SAME DATE: {d} | Path1: {old_entry['path']} | Path2: {full_path}")
                else:
                    available_dirs[d] = {
                        'path': full_path,
                        'date': lc_date,
                        'id': parsed_id,
                        'age': parsed_age,
                        'basename': d
                    }

# Prepare list for matching logic
dir_list = list(available_dirs.values())

# Group dirs by ID for matching context
dirs_by_id = {}
for d in dir_list:
    dirs_by_id.setdefault(d['id'], []).append(d)

# Annotate ambiguous ages
for pid, d_list in dirs_by_id.items():
    has_30 = any(d['age'] == 30 for d in d_list)
    has_large = any((d['age'] is not None and d['age'] > 30) for d in d_list)
    
    for d in d_list:
        if d['age'] is None:
            if has_30 and not has_large:
                d['inferred_age_cat'] = 'large'
            elif has_large and not has_30:
                d['inferred_age_cat'] = '30'

# 2. Process Samples
samples = []
with open('chicken_GTEX_GENOME/samples.txt', 'r') as f:
    for line in f:
        line = line.strip()
        if not line: continue
        sid, age = parse_sample_name(line)
        samples.append({'name': line, 'id': sid, 'age': age})

matches = []

for s in samples:
    sid = s['id']
    sage = s['age']
    
    candidates = dirs_by_id.get(sid, [])
    best_match = None
    
    target_cat = '30' if sage == 30 else 'large'
    
    potential_matches = []
    for p in candidates:
        p_age = p['age']
        p_cat = None
        if p_age is not None:
            p_cat = '30' if p_age == 30 else 'large'
        elif 'inferred_age_cat' in p:
            p_cat = p['inferred_age_cat']
        
        if p_cat == target_cat:
             potential_matches.append(p)
        elif p_cat is None and len(candidates) == 1:
             potential_matches.append(p)

    if len(potential_matches) > 0:
        # If multiple, prefer exact age match
        explicit = [p for p in potential_matches if p['age'] == sage]
        if explicit:
            best_match = explicit[0]
        else:
            best_match = potential_matches[0]
    
    r1_path = "NOT_FOUND"
    r2_path = "NOT_FOUND"
    
    if best_match:
        r1, r2 = find_r1_r2(best_match['path'])
        if r1: r1_path = r1
        if r2: r2_path = r2
        
    matches.append({
        'SampleName': s['name'],
        'R1': r1_path,
        'R2': r2_path
    })

# 3. Write CSV
with open('sample_location_index.csv', 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=['SampleName', 'R1', 'R2'])
    writer.writeheader()
    writer.writerows(matches)

print("Done processing samples.")
print("\n--- Duplicates / Updates Log ---")
if duplicates_log:
    for log in sorted(duplicates_log):
        print(log)
else:
    print("No duplicates found.")
