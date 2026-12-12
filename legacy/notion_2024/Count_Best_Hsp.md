# Count_Best_Hsp

Source: Notion page 575e8061ac804364a705d4e62b974ee9

[file: https://prod-files-secure.s3.us-west-2.amazonaws.com/2d92f650-f408-4382-8fbb-30cd1d85d6d9/23bce9d4-116a-4079-b2cb-3a55dfe5491e/Count_Best_Hsp.py] Count_Best_Hsp.py

#### Terminal

#### Código

```python
python Count_Best_Hsp.py -i resultados_blastx_mexico.xml
```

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

def get_best_hsp(hsps):
    valid_hsps = [hsp for hsp in hsps if is_hsp_valid(hsp)]
    valid_hsps.sort(key=lambda x: (int(x.find('Hsp_align-len').text), -float(x.find('Hsp_evalue').text)))
    return valid_hsps[0] if valid_hsps else None

# Arguments
args = parse_args()

# Parse XML file
tree = ET.parse(args.input)
root = tree.getroot()

# Variables
families = ["Adhesin", "Cadherin", "Catenin", "Collagen", "Fibronectin", 
"Alpha catulin", "Adhesion", "Claudin", "GAIN domain", "Immunoglobulin",
"Integrin", "Intercellular adhesion molecule", "Invasin", "Laminin", 
"Lectin", "Plekstrin Homology Domain", "Selectin", "Triple Helix Repeat",
"Vimentin", "Protocadherin", "Dystrophin", "Cell-cell adhesion",
"Bacteria adhesin", "Aggrecan", "Adhesion GPCr"]

results = {}

for hit in root.findall(".//Hit"):
    hit_def = hit.find("Hit_def").text
    protein_families_found = get_protein_family(hit_def, families)
    
    for family in protein_families_found:
        hsps = hit.findall('.//Hsp')
        best_hsp = get_best_hsp(hsps)
        
        if best_hsp:
            align_len = int(best_hsp.find('Hsp_align-len').text)
            evalue = float(best_hsp.find('Hsp_evalue').text)
            identity_percent = (int(best_hsp.find('Hsp_identity').text) / align_len) * 100
            coverage = align_len / int(hit.find('Hit_len').text) * 100
            
            if family not in results:
                results[family] = {"count": 0, "evalues": [], "identities": [], "coverages": []}
                
            results[family]["count"] += 1
            results[family]["evalues"].append(evalue)
            results[family]["identities"].append(identity_percent)
            results[family]["coverages"].append(coverage)

# Convert results to dataframe
data = []
for family, values in results.items():
    avg_evalue = sum(values["evalues"]) / len(values["evalues"])
    avg_identity = sum(values["identities"]) / len(values["identities"])
    avg_coverage = sum(values["coverages"]) / len(values["coverages"])
    
    data.append([family, values["count"], avg_coverage, avg_identity, avg_evalue])

df = pd.DataFrame(data, columns=["Protein_Family", "Best_HSPs_Count", "Avg_Coverage", "Avg_Identity", "Avg_EValue"])
df.to_csv(args.output, index=False)
```

#### Resultado esperado

[file: https://prod-files-secure.s3.us-west-2.amazonaws.com/2d92f650-f408-4382-8fbb-30cd1d85d6d9/58d0c935-e595-465b-819d-9218181603ab/output.csv] output.csv

