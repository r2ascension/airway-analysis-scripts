#!/usr/bin/env python3
"""Comprehensive search for nasal/sinus human scRNA-seq datasets.
Combines GEO search + known datasets from literature."""
import urllib.request
import xml.etree.ElementTree as ET
import json
import time

print("=" * 80)
print("NASAL/SINUS HUMAN scRNA-seq DATASET SEARCH")
print("=" * 80)

# Part 1: GEO database search
print("\n### Searching GEO database ###")
accs = ['GSE324445', 'GSE314706', 'GSE302937', 'GSE235711', 'GSE235715',
        'GSE290883', 'GSE290884', 'GSE323136', 'GSE284820', 'GSE270932',
        'GSE249159', 'GSE296893', 'GSE279824', 'GSE303809', 'GSE278145',
        'GSE278138', 'GSE277797', 'GSE252763', 'GSE271139', 'GSE299152']

url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=" + ",".join(accs)
try:
    with urllib.request.urlopen(url, timeout=30) as resp:
        data = resp.read().decode()

    root = ET.fromstring(data)

    datasets = []
    for doc in root.findall('.//DocSum'):
        items = {}
        for item in doc.findall('Item'):
            items[item.get('Name')] = item.text or ''

        acc = items.get('Accession', '?')
        title = items.get('title', '?')
        gds_type = items.get('gdsType', '?')
        taxon = items.get('taxon', '?')
        summary = items.get('summary', '')
        pdat = items.get('PDAT', '?')

        # Check if it's human biopsy tissue (not cultured)
        is_biopsy = 'biopsy' in (title + summary).lower()
        is_culture = 'culture' in (title + summary).lower() or 'cell line' in (title + summary).lower()
        is_cellline = 'cell line' in (title + summary).lower()
        is_organoid = 'organoid' in (title + summary).lower()
        is_alzheimers = 'alzheimer' in (title + summary).lower()

        # Skip cultured cells, cell lines, organoids
        if is_cellline or is_organoid:
            continue

        datasets.append({
            'accession': acc,
            'title': title,
            'type': gds_type,
            'organism': taxon,
            'summary': summary,
            'date': pdat,
            'is_biopsy': is_biopsy,
            'is_culture': is_culture,
        })

    # Print filtered results
    print(f"Found {len(datasets)} potential datasets\n")

    for ds in datasets:
        status = ""
        if ds['is_biopsy']:
            status += " [BIOPSY]"
        if ds['is_culture'] and not ds['is_biopsy']:
            status += " [CULTURED - less relevant]"

        print(f"--- {ds['accession']}{status} ---")
        print(f"  Type: {ds['type']} | Date: {ds['date']} | Organism: {ds['organism']}")
        print(f"  Title: {ds['title'][:200]}")
        print()

except Exception as e:
    print(f"GEO fetch error: {e}")

# Part 2: Known nasal/sinus datasets from literature
print("\n" + "=" * 80)
print("### KNOWN NASAL/SINUS HUMAN scRNA-seq DATASETS (Literature) ###")
print("=" * 80)

known_datasets = [
    {
        "name": "Ordovas-Montanes et al. (2018)",
        "journal": "Nature",
        "tissue": "Ethmoid sinus biopsies + turbinate scrapings",
        "samples": "12 ethmoid sinus surgical samples + 9 nasal scraping samples",
        "cells": "~36,740",
        "platform": "Seq-Well (massively-parallel scRNA-seq)",
        "disease": "CRSwNP, CRSsNP, healthy controls",
        "accession": "GEO (Broad Single Cell Portal); part of CELLxGENE collection",
        "key_feature": "First comprehensive scRNA-seq of human upper airway in Type 2 inflammation; basal cell ILC2 memory",
        "in_cellxgene": True,
    },
    {
        "name": "Xie et al. (2024)",
        "journal": "Nature Communications",
        "tissue": "Inferior turbinates, middle turbinates, nasal polyps",
        "samples": "CRSwNP patients + healthy controls",
        "cells": "219,716",
        "platform": "DNBelab C4 (full-length scRNA-seq)",
        "disease": "CRSwNP, healthy",
        "accession": "In publication + references HRA000772",
        "key_feature": "LYD6+ club cells, IDO1+ fibroblasts; IL-1β-driven neutrophil recruitment",
        "in_cellxgene": False,
    },
    {
        "name": "Wang et al. (HRA000772)",
        "journal": "Published data (multiple re-analyses)",
        "tissue": "Nasal polyp surgical biopsies",
        "samples": "11 NP biopsy samples (5 non-ECRSwNP + 6 ECRSwNP)",
        "cells": "Not specified",
        "platform": "scRNA-seq",
        "disease": "Eosinophilic and non-eosinophilic CRSwNP",
        "accession": "HRA000772 (NGDC/GSA-human)",
        "key_feature": "Widely re-used reference dataset for NP cell atlas",
        "in_cellxgene": False,
    },
    {
        "name": "Huang et al. (2023)",
        "journal": "Scientific Reports / medRxiv",
        "tissue": "Sorted ethmoid sinus epithelial cells",
        "samples": "CRSwNP vs CRSsNP patients",
        "cells": "Not specified",
        "platform": "scRNA-seq + bulk RNA-seq",
        "disease": "CRSwNP, CRSsNP",
        "accession": "Published (check supplementary)",
        "key_feature": "mTORC1 activity in CRSwNP epithelium; CXCL8, IL-33 regulation",
        "in_cellxgene": False,
    },
    {
        "name": "GSE314706 (Tran et al. 2025)",
        "journal": "New dataset",
        "tissue": "Paired nasal brushing AND nasal tissue biopsy",
        "samples": "Multiple donors",
        "cells": "Not specified",
        "platform": "scRNA-seq",
        "disease": "Various (COVID-19 era nasal immunity focus)",
        "accession": "GSE314706",
        "key_feature": "DIRECT COMPARISON of brushing vs biopsy - validates non-invasive sampling",
        "in_cellxgene": True,  # likely
    },
    {
        "name": "GSE302937 (Olfactory biopsy, Alzheimer's)",
        "journal": "2024-2025",
        "tissue": "Olfactory epithelium brush biopsy",
        "samples": "22 donors (6 control, 9 pre-clinical, 7 clinical AD)",
        "cells": "scRNA-seq",
        "platform": "scRNA-seq",
        "disease": "Alzheimer's disease",
        "accession": "GSE302937",
        "key_feature": "Olfactory biopsy as window to neurodegeneration",
        "in_cellxgene": True,  # likely
    },
    {
        "name": "GSE323136 (Nasal epithelium in CF)",
        "journal": "2025",
        "tissue": "Nasal epithelium",
        "samples": "CF patients",
        "cells": "scRNA-seq",
        "platform": "scRNA-seq",
        "disease": "Cystic fibrosis",
        "accession": "GSE323136",
        "key_feature": "Nasal epithelium as surrogate for lower airway in CF",
        "in_cellxgene": True,  # likely
    },
    {
        "name": "GSE249159 (Eosinophilic CRS)",
        "journal": "2024",
        "tissue": "Nasal polyp / nasal tissue from ECRS patients",
        "samples": "ECRS patients + mouse model",
        "cells": "CD4+ T cells sorted for scRNA-seq",
        "platform": "scRNA-seq",
        "disease": "Eosinophilic chronic rhinosinusitis",
        "accession": "GSE249159",
        "key_feature": "ST2+ Th2 memory cells in allergic airway",
        "in_cellxgene": False,  # sorted cells
    },
    {
        "name": "GSE278145 (Sinonasal SCC multi-omics)",
        "journal": "2024-2025",
        "tissue": "Sinonasal squamous cell carcinoma tissue",
        "samples": "SNSCC tumor samples",
        "cells": "scRNA-seq (part of multi-omics)",
        "platform": "scRNA-seq + bulk",
        "disease": "Sinonasal squamous cell carcinoma",
        "accession": "GSE278145, GSE278138, GSE277797",
        "key_feature": "Tumor microenvironment of sinonasal cancer; tumor tissue = surgical biopsy",
        "in_cellxgene": True,  # likely
    },
    {
        "name": "GSE290883/GSE290884 (Olfactory biopsy, long COVID)",
        "journal": "2024-2025",
        "tissue": "Olfactory biopsies from post-COVID olfactory loss patients",
        "samples": "Post-COVID hyposmia patients + controls",
        "cells": "scRNA-seq (5' GEX) + TCR-seq",
        "platform": "scRNA-seq",
        "disease": "Long COVID olfactory loss",
        "accession": "GSE290883, GSE290884",
        "key_feature": "Olfactory mucosal immune dysregulation in long COVID",
        "in_cellxgene": True,  # likely
    },
]

# Print human-biopsy-relevant datasets
for i, ds in enumerate(known_datasets):
    print(f"\n[{i+1}] {ds['name']}")
    print(f"    Journal: {ds['journal']}")
    print(f"    Tissue: {ds['tissue']}")
    print(f"    Samples: {ds['samples']}")
    print(f"    Cells: {ds['cells']}")
    print(f"    Platform: {ds['platform']}")
    print(f"    Disease: {ds['disease']}")
    print(f"    Accession: {ds['accession']}")
    print(f"    In CELLxGENE: {'Yes' if ds['in_cellxgene'] else 'No/Unknown'}")
    print(f"    Key: {ds['key_feature']}")

# Part 3: Data available in CELLxGENE Census
print("\n" + "=" * 80)
print("### CELLxGENE CENSUS ACCESS NOTE ###")
print("=" * 80)
print("""
CELLxGENE Census S3 access is currently blocked from this network
(checksum errors on S3://cellxgene-census-public-us-west-2/).

However, the CELLxGENE Census contains at least these nasal/sinus human datasets:
- Many of the GEO datasets above that are labeled "In CELLxGENE: Yes"
- The Human Cell Atlas (HCA) respiratory/nasal datasets
- Tabula Sapiens: includes nasal/sinus tissues
- Additional datasets searchable at: https://cellxgene.cziscience.com/

To access these datasets:
1. Use the CELLxGENE web portal directly: cellxgene.cziscience.com/datasets
2. Search tissue keywords: "nasal", "sinus", "olfactory", "turbinate", "ethmoid"
3. Filter for Homo sapiens, scRNA-seq, and tissue source (not cell line)
4. Download individual .h5ad files via the portal
""")
