import yaml
import os
import requests
rutas_genomas={
    "Homo_sapiens":"https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
    "Mus_musculus":"https://ftp.ensembl.org/pub/release-110/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz"
}

with open("txt/genomas.txt") as f:
    for line in f:
        organism = line.strip()
        url=rutas_genomas[organism].get(organism)
        if url is None:
            print(f"No URL found for organism: {organism}")
            continue
        output_path=f"db/genomes/{organism}.fa.gz"
        r=requests.get(url, stream=True)
        r.raise_for_status()
        
        with open(output_path, "wb") as outfile:
            for chunk in r.iter_content(chunk_size=8192):
                outfile.write(chunk)
        print(f"Downloaded genome for {organism} on {output_path}")
        
print("******Completed*****")