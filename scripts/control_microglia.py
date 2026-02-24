import subprocess
import xml.etree.ElementTree as ET
import re
import csv
import os
from collections import defaultdict

# ── Snakemake inputs ────────────────────────────────────────────────────────
accession_file = snakemake.input[0]   # lista de accesiones a consultar en SRA
metadata_tsv   = snakemake.input[1]   # metadata_microglia.tsv

# ── Palabras clave biológicas ────────────────────────────────────────────────
keywords = ["microglia", "exosome", "extracellular vesicle",
            "extracellular vesicles", "evs"]

# ════════════════════════════════════════════════════════════════════════════
# FUNCIÓN AUXILIAR: consultar un accession en SRA y extraer metadata
# ════════════════════════════════════════════════════════════════════════════
def query_sra(acc):
    """
    Consulta SRA para un accession y devuelve un dict con
    {run_accession, treatment, cell_line, tissue, organism}
    o None si hay error.
    """
    cmd = f"esearch -db sra -query {acc} | efetch -format xml"
    try:
        xml_output = subprocess.check_output(cmd, shell=True, text=True)
    except subprocess.CalledProcessError:
        print(f"  ✗ Error al procesar {acc}")
        return None, None
    try:
        root = ET.fromstring(xml_output)
    except ET.ParseError:
        print(f"  ✗ Error al parsear XML de {acc}")
        return None, None

    # RUN accession
    run_elem      = root.find(".//RUN")
    run_accession = run_elem.attrib.get("accession") if run_elem is not None else acc

    # Atributos del sample
    treatment, cell_line, tissue, organism = None, None, None, None

    for attr in root.findall(".//SAMPLE_ATTRIBUTE"):
        tag_elem = attr.find("TAG")
        val_elem = attr.find("VALUE")
        if tag_elem is not None and val_elem is not None:
            tag = tag_elem.text.lower().strip()
            val = val_elem.text.strip()
            if tag == "treatment":
                treatment = val
            elif tag == "cell_line":
                cell_line = val
            elif tag == "tissue":
                tissue = val

    org_elem = root.find(".//SAMPLE_NAME/SCIENTIFIC_NAME")
    if org_elem is not None and org_elem.text:
        organism = org_elem.text.strip()

    # Inferir tratamiento si no viene explícito
    if not treatment:
        for tag in ["TITLE", "DESIGN_DESCRIPTION"]:
            elem = root.find(f".//{tag}")
            if elem is not None and elem.text:
                m = re.search(
                    r"((?:QD|LPS|NaCl|Dex|treated|control)[\w\s\-]*group\s*\d+|"
                    r"treated\s*with\s*[A-Za-z0-9\-\s]+|control)",
                    elem.text, re.IGNORECASE
                )
                if m:
                    treatment = m.group(0).strip()
                    break

    meta = {
        "treatment": treatment or "N/A",
        "cell_line": cell_line or "N/A",
        "tissue":    tissue    or "N/A",
        "organism":  organism  or "N/A",
    }
    return run_accession, meta


# ════════════════════════════════════════════════════════════════════════════
# 1. Leer el TSV local → mapas PRJNA ↔ SRR
# ════════════════════════════════════════════════════════════════════════════
prjna_to_runs = defaultdict(list)   # PRJNA → [SRR, ...]
run_to_prjna  = {}                  # SRR   → PRJNA

with open(metadata_tsv, newline="") as f:
    reader = csv.DictReader(f)
    for row in reader:
        run   = row["Run"].strip()
        prjna = row["BioProject"].strip()
        if run and prjna:
            prjna_to_runs[prjna].append(run)
            run_to_prjna[run] = prjna

# ════════════════════════════════════════════════════════════════════════════
# 2. Primera ronda: consultar accession_file en SRA
# ════════════════════════════════════════════════════════════════════════════
metadata_map               = {}   # SRR → {treatment, cell_line, tissue, organism}
microglia_exo_control_runs = []
queried_runs               = set()

with open(accession_file) as f:
    for line in f:
        acc = line.strip()
        if not acc:
            continue
        print(f"[Ronda 1] Procesando {acc}...")

        run_accession, meta = query_sra(acc)
        if run_accession is None:
            continue

        metadata_map[run_accession] = meta
        queried_runs.add(run_accession)

        xml_text = ""   # reutilizamos la detección de keywords con una segunda llamada ligera
        # Re-fetch solo el XML en texto plano para la búsqueda de keywords
        cmd = f"esearch -db sra -query {acc} | efetch -format xml"
        try:
            xml_text = subprocess.check_output(cmd, shell=True, text=True).lower()
        except subprocess.CalledProcessError:
            pass

        if any(k in xml_text for k in keywords) and meta["treatment"] != "N/A" \
                and "control" in meta["treatment"].lower():
            microglia_exo_control_runs.append(run_accession)

# ════════════════════════════════════════════════════════════════════════════
# 3. Agrupar controles por PRJNA
# ════════════════════════════════════════════════════════════════════════════
prjna_results = {}   # PRJNA → {control_runs, all_runs, organism}

for run in microglia_exo_control_runs:
    prjna = run_to_prjna.get(run)
    if prjna is None:
        print(f"  ⚠ {run} no encontrado en el TSV; se omite agrupación por PRJNA.")
        continue

    if prjna not in prjna_results:
        prjna_results[prjna] = {
            "control_runs": [],
            "all_runs":     prjna_to_runs[prjna],
            "organism":     metadata_map[run]["organism"],
        }
    prjna_results[prjna]["control_runs"].append(run)

# ════════════════════════════════════════════════════════════════════════════
# 3.5. Segunda ronda: consultar en SRA los runs del PRJNA que NO estaban
#      en accession_file (runs de condición sin metadata todavía)
# ════════════════════════════════════════════════════════════════════════════
runs_to_query_round2 = []
for prjna, info in prjna_results.items():
    for run in info["all_runs"]:
        if run not in queried_runs:
            runs_to_query_round2.append(run)

if runs_to_query_round2:
    print(f"\n[Ronda 2] {len(runs_to_query_round2)} runs sin metadata — consultando SRA...")
    for acc in runs_to_query_round2:
        print(f"[Ronda 2] Procesando {acc}...")
        run_accession, meta = query_sra(acc)
        if run_accession is None:
            # Guardar placeholder para no dejar el run sin entrada
            metadata_map[acc] = {
                "treatment": "N/A",
                "cell_line": "N/A",
                "tissue":    "N/A",
                "organism":  "N/A",
            }
            continue
        metadata_map[run_accession] = meta
        queried_runs.add(run_accession)
else:
    print("\n[Ronda 2] Todos los runs del PRJNA ya tenían metadata. No se necesitan consultas adicionales.")

# ════════════════════════════════════════════════════════════════════════════
# 4. Mostrar resultados en consola
# ════════════════════════════════════════════════════════════════════════════
print("\n" + "=" * 60)
print("Resultados generales (todos los runs procesados):")
for run, meta in metadata_map.items():
    print(f"  {run}: treatment={meta['treatment']}, cell_line={meta['cell_line']}, "
          f"tissue={meta['tissue']}, organism={meta['organism']}")

print("\nRuns microglia/exosoma + control detectados:")
for run in microglia_exo_control_runs:
    print(f"  {run}")

print(f"\nTotal controles: {len(microglia_exo_control_runs)}")

print("\nPRJNAs con sus runs completos (control + condición):")
for prjna, info in prjna_results.items():
    control_set    = set(info["control_runs"])
    condition_runs = [r for r in info["all_runs"] if r not in control_set]
    print(f"\n  {prjna}  (organismo: {info['organism']})")
    print(f"    Runs control   ({len(info['control_runs'])}): {', '.join(info['control_runs'])}")
    print(f"    Runs condición ({len(condition_runs)}):  {', '.join(condition_runs) or 'ninguno en TSV'}")
    print(f"    Total runs en TSV: {len(info['all_runs'])}")

# ════════════════════════════════════════════════════════════════════════════
# 5. Guardar archivos de salida
# ════════════════════════════════════════════════════════════════════════════

# 5a. Solo controles microglia/exosoma
with open("txt/microglia_exosome_control.txt", "w") as out:
    out.write("Run\tOrganism\n")
    for run in microglia_exo_control_runs:
        out.write(f"{run}\t{metadata_map[run]['organism']}\n")

# 5b. Todos los SRR por PRJNA con tratamiento real (ahora con metadata de ronda 2)
with open("txt/microglia_exosome_all_by_prjna.txt", "w") as out:
    out.write("PRJNA\tOrganism\tGroup\tTreatment\tRun\n")
    for prjna, info in prjna_results.items():
        organism    = info["organism"]
        control_set = set(info["control_runs"])
        for run in info["all_runs"]:
            group         = "control" if run in control_set else "condition"
            treatment_val = metadata_map.get(run, {}).get("treatment", "N/A")
            out.write(f"{prjna}\t{organism}\t{group}\t{treatment_val}\t{run}\n")


print("\n✓ Archivos generados:")
print("   txt/microglia_exosome_control.txt         (solo controles)")
print("   txt/microglia_exosome_all_by_prjna.txt    (todos los SRR por PRJNA con grupo y tratamiento real)")
