# filtrado_hsp_mish

Source: Notion page b1675017c6cd406e9c2467ddb0410d07

[file: https://prod-files-secure.s3.us-west-2.amazonaws.com/2d92f650-f408-4382-8fbb-30cd1d85d6d9/56c5513c-2428-4223-9923-dd57f5f17e67/filtrado_hsp_mish.py] filtrado_hsp_mish.py

#### Terminal

```python
python filtrado_hsp_mish.py -i resultado_blast_huancayo.xml
```

#### Código

```python
import xml.etree.ElementTree as ET
import re
import pandas as pd
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description='Parse BLAST XML results and generate summary table.')
    parser.add_argument('-i', '--input', required=True, help='Input BLAST XML file.')
    parser.add_argument('-o', '--output', default='output.csv', help='Output CSV file. Default name is output.csv')
    return parser.parse_args()

def get_protein_family(hit_description, protein_families):
    families_found = []
    for family in protein_families:
        if family == "Adhesion":
            # Use \b to enforce that we only get whole word matches
            pattern = rf"\b{family.lower()}s?\b" # \badhesions?\b
        else:
            pattern = r'\b' + re.escape(family.lower()) + r'\b'

        # Checking if a pattern (family) was found
        if re.search(pattern, hit_description.lower()):
            families_found.append(family)
    return families_found


def is_hsp_valid(hsp):
    align_len = int(hsp.find('Hsp_align-len').text)
    evalue = float(hsp.find('Hsp_evalue').text)
    identity_percent = (int(hsp.find('Hsp_identity').text) / align_len) * 100
    return align_len > 50 and evalue <= 1e-10 and identity_percent > 30

def get_filtered_hsps(hsps):
    filtered_hsps = [hsp for hsp in hsps if is_hsp_valid(hsp)]
    filtered_hsps.sort(key=lambda x: int(x.find('Hsp_align-len').text), reverse=True)
    non_nested_hsps = []
    for i, hsp in enumerate(filtered_hsps):
        query_from = int(hsp.find('Hsp_query-from').text)
        query_to = int(hsp.find('Hsp_query-to').text)
        if not any(int(h.find('Hsp_query-from').text) <= query_from and int(h.find('Hsp_query-to').text) >= query_to for h in filtered_hsps[i+1:]):
            non_nested_hsps.append(hsp)
    return non_nested_hsps

args = parse_args()
tree = ET.parse(args.input)
root = tree.getroot()

families = [ ... ] # No changes here

results = {family: {'count': 0, 'avg_identity': 0, 'avg_align_len': 0} for family in families}

for hit in root.findall(".//Hit"):
    hit_def = hit.find("Hit_def").text
    protein_families = get_protein_family(hit_def, families)
    filtered_hsps = get_filtered_hsps(hit.findall(".//Hsp"))
    
    for hsp in filtered_hsps:
        align_len = int(hsp.find('Hsp_align-len').text)
        identity = int(hsp.find('Hsp_identity').text)
        for family in protein_families:
            results[family]['count'] += 1
            results[family]['avg_identity'] += identity / align_len
            results[family]['avg_align_len'] += align_len

# Calculate averages
for family, data in results.items():
    if data['count'] != 0:
        data['avg_identity'] = (data['avg_identity'] / data['count']) * 100
        data['avg_align_len'] = data['avg_align_len'] / data['count']

data_list = [[family, data['count'], data['avg_identity'], data['avg_align_len']] for family, data in results.items()]
df = pd.DataFrame(data_list, columns=["Protein_Family", "Filtered_HSPs", "Avg Identity Filtered HSPs (%)", "Avg Filtered HSP Align Length"])

df.to_csv(args.output, index=False)

print()
print(df.to_string(index=False))
print()
```


