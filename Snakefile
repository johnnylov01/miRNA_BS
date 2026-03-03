import yaml

def load_samples():
    with open("config/samples_config.yaml") as f:
        return yaml.safe_load(f)['samples']

configfile: "config/samples_config.yaml"

SAMPLES = config["samples"]

RNA_SAMPLES = [s for s in SAMPLES if s["strategy"] == "RNA-Seq"]
MIRNA_SAMPLES = [s for s in SAMPLES if s["strategy"] == "miRNA-Seq"]
NCRNA_SAMPLES = [s for s in SAMPLES if s["strategy"] == "ncRNA-Seq"]


rule all:
    input:
        "config/samples_config.yaml",
        "Pipeline/Projects/SINGLE/{organism}/{bioproject}/{run}/raw_data/{run}_1.fastq.gz"
        # expand(
        #     "Pipeline/Projects/{layout}/{organism}/{bioproject}/{run}/raw_data/{run}_2.fastq.gz",
        #     zip,
        #     layout=[s["layout"].upper() for s in paired_samples()],
        #     organism=[s["organism"] for s in paired_samples()],
        #     bioproject=[s["bioproject"] for s in paired_samples()],
        #     run=[s["run"] for s in paired_samples()],
        # )
rule filtro1:
    input:
        "db/DB_Microglial_exosomes_literature.xlsx"
    output:
        temp("txt/projects.txt"),
        temp("txt/sras.txt")
    script:
        "scripts/selector.py"

rule microglia:
    input:
        "txt/projects.txt",
        "db/DB_Microglial_exosomes_literature.xlsx"
    output:
        temp("txt/microglia_projects.txt")
    log:
        "logs/log_metadata.log"
    script:
        "scripts/Filter_Microglia.py"

rule Metadata_Microglia:
    input:
        "txt/microglia_projects.txt"
    output:
        "data/metadata_microglia.tsv"
    log:
        "logs/log_metadata_MC.log"
    shell:
        """
        #Consulta a NCBI SRA para obtener la metadata de los proyectos
        QUERY=$(awk '{{printf "%s%s", sep, $0; sep=" OR "}}' {input})
        #Impresión de la consulta (para debugging)
        echo "La consulta a NCBI es:"
        echo "$QUERY"
    
        #Búsqueda
        (esearch -db sra -query "$QUERY" | efetch -format runinfo > {output}) 2> {log}
        """
rule clean_srr:
    input:
        "data/metadata_microglia.tsv"
    output:
        "txt/srrs_clean.txt"
    log:
        "logs/clean_srr.log"
    script:
        "scripts/clean_srr.py"

rule control_Microglia:
    input:
        "txt/srrs_clean.txt",
        "data/metadata_microglia.tsv"
    output:
        "txt/microglia_exosome_all_by_prjna.txt"
    script:
        "scripts/control_microglia.py"

rule seq_type:
    input:
        "txt/microglia_exosome_all_by_prjna.txt",
        "data/metadata_microglia.tsv"
    output:
        "txt/seq_clasification.txt"
    script:
        "scripts/clasificacion_seq.py"


rule config_samples:
    input:
        "Pipeline"
    output:
        "config/samples_config.yaml"
    script:
        "scripts/create_config.py"


rule obtain_file:
    input:
        "Pipeline/{strategy}/{layout}/{organism}/{bioproject}/{run}"
    output:
        directory("Pipeline/{strategy}/{organism}/{bioproject}/{run}/data")    
    shell:
        """
        fasterq-dump {wildcards.run} \
            --split-files \
            --outdir {output}
            --progress
        qzip {output}/*.fastq
        """

DIR_MIRNA_SINGLE="Pipeline/miRNA-Seq/SINGLE/{organism}/{bioproject}/{run}"
DIR_MIRNA_PAIRED="Pipeline/miRNA-Seq/PAIRED/{organism}/{bioproject}/{run}"
DIR_RNA_SINGLE="Pipeline/RNA-Seq/SINGLE/{organism}/{bioproject}/{run}"
DIR_RNA_PAIRED="Pipeline/RNA-Seq/PAIRED/{organism}/{bioproject}/{run}"
DIR_NCRNA_SINGLE="Pipeline/ncRNA-Seq/SINGLE/{organism}/{bioproject}/{run}"
DIR_NCRNA_PAIRED="Pipeline/ncRNA-Seq/PAIRED/{organism}/{bioproject}/{run}"

########################### TRIMMING #######################################

#================================miRNA-Seq PAIRED===================================
rule trimgal_mirna:
    input:
        f"{DIR_MIRNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_MIRNA_PAIRED}/data/{{run}}_2.fastq"  
    output:
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R1_val_1.fq.gz",
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R2_val_2.fq.gz"
    params:
        outdir=f"{DIR_MIRNA_PAIRED}/trimming"
    shell:
        """
        trim_galore --small_rna --paired --length 17 --fastqc --gzip -o {params.outdir} {input[0]} {input[1]}
        """
#================================miRNA-Seq SINGLE=====================================
rule trimgal_mirna_single:
    input:
        f"{DIR_MIRNA_SINGLE}/data/{{run}}_1.fastq"
    output:
        f"{DIR_MIRNA_SINGLE}/trimming/{{run}}_trimmed.fq.gz"
    params:
        outdir=f"{DIR_MIRNA_SINGLE}/trimming"
    shell:
        """
        trim_galore --small_rna --length 17 --fastqc --gzip -o {params.outdir} {input}
        """
#================================RNA-Seq PAIRED===================================
rule trimgal_rna_paired:
    input:
        f"{DIR_RNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_RNA_PAIRED}/data/{{run}}_2.fastq"
    output:
        f"{DIR_RNA_PAIRED}/trimming/{{run}}_R1_val_1.fq.gz",
        f"{DIR_RNA_PAIRED}/trimming/{{run}}_R2_val_2.fq.gz"
    params:
        outdir=f"{DIR_RNA_PAIRED}/trimming"
    shell:
        """
        trim_galore --paired \
            --quality 20 \
            --phred33 \
            --length 20 \
            --trim-n \
            --fastqc \
            --cores 4 \
            -o {params.outdir} \
            {input[0]} {input[1]}
        """
#================================RNA-Seq SINGLE===================================

rule trimgal_rna_single:
    input:
        f"{DIR_RNA_SINGLE}/data/{{run}}_1.fastq"
    output:
        f"{DIR_RNA_SINGLE}/trimming/{{run}}_trimmed.fq.gz"
    params:
        outdir=f"{DIR_RNA_SINGLE}/trimming"
    shell:
        """
        trim_galore \
            --quality 20 \
            --phred33 \
            --trim-n \
            --fastqc \
            --cores 4 \
            -o {params.outdir} \
            {input}
        """

#================================ncRNA-Seq PAIRED===================================
rule trimgal_ncrna_paired:
    input:
        f"{DIR_NCRNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_NCRNA_PAIRED}/data/{{run}}_2.fastq"
    output:
        f"{DIR_NCRNA_PAIRED}/trimming/{{run}}_R1_val_1.fq.gz",
        f"{DIR_NCRNA_PAIRED}/trimming/{{run}}_R2_val_2.fq.gz"
    params:
        outdir=f"{DIR_NCRNA_PAIRED}/trimming"
    shell:
        """
        trim_galore --paired \
            --length 18 \
            --max_length 200 \
            --quality 20 \
            --trim-n \
            -o {params.outdir} \
            {input[0]} {input[1]}
        """
#================================ncRNA-Seq SINGLE===================================
rule trimgal_ncrna_single:
    input:
        f"{DIR_NCRNA_SINGLE}/data/{{run}}_1.fastq"
    output:
        f"{DIR_NCRNA_SINGLE}/trimming/{{run}}_trimmed.fq.gz"
    params:
        outdir=f"{DIR_NCRNA_SINGLE}/trimming"
    shell:
        """
        trim_galore \
            --length 18 \
            --max_length 200 \
            -q 20 \
            --trim-n \
            -o {params.outdir} \
            {input}
        """
# *******************Obtención de genomas y archivos de anotación*******************
rule obtain_genomes:
    output:
        "references/genomes/Mus_musculus.GRCm39.dna.primary_assembly.fa",
        "references/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
    shell:
        """
        wget https://ftp.ensembl.org/pub/release-113/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz -P references/genomes/
        gunzip references/genomes/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz
        wget https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz -P references/genomes/
        gunzip references/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
        """
rule obtain_gtf:
    output:
        "references/annotations/Homo_sapiens.GRCh38.112.gtf",
        "references/annotations/Mus_musculus.GRCm39.112.gtf"
    shell:
        """
        wget https://ftp.ensembl.org/pub/release-112/gtf/mus_musculus/Mus_musculus.GRCm39.112.gtf.gz -P references/annotations
        gunzip references/annotations/Mus_musculus.GRCm39.112.gtf.gz
        wget https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz -P references/annotations
        gunzip references/annotations/Homo_sapiens.GRCh38.112.gtf.gz
        """

rule obtain_mature_and_hairpin:
    output:
        "references/mature/mature.fa",
        "references/hairpin/hairpin.fa"
    shell:
        """
        wget https://mirbase.org/download/mature.fa -P references/mature
        wget https://mirbase.org/download/hairpin.fa -P references/hairpin
        """
# *******************Pre procesamiento de archivos para miRNA-seq*******************
rule filter_hairpin_mature:
    input:
        "references/hairpin/hairpin.fa",
        "references/mature/mature.fa"
    output:
        "references/hairpin/hairpin_mmu.fa",
        "references/hairpin/hairpin_hsa.fa",
        "references/mature/mature_mmu.fa",
        "references/mature/mature_hsa.fa",
        "references/hairpin/hairpin_mmu_renamed.fa",
        "references/hairpin/hairpin_hsa_renamed.fa",
        "references/mature/mature_mmu_renamed.fa",
        "references/mature/mature_hsa_renamed.fa"
    shell:
        """
        awk '/^>/ {p = ($0 ~ /mmu/)} p' {input[0]} > {output[0]}
        awk '/^>/ {p = ($0 ~ /hsa/)} p' {input[0]} > {output[1]}
        awk '/^>/ {p = ($0 ~ /mmu/)} p' {input[1]} > {output[2]}
        awk '/^>/ {p = ($0 ~ /hsa/)} p' {input[1]} > {output[3]}

        remove_white_space_in_id.pl {output[0]} > {output[4]}
        remove_white_space_in_id.pl {output[1]} > {output[5]}
        remove_white_space_in_id.pl {output[2]} > {output[6]}
        remove_white_space_in_id.pl {output[3]} > {output[7]}
        """
        
rule rna_to_dna:
    input:
        "references/mature/mature_mmu_renamed.fa",
        "references/mature/mature_hsa_renamed.fa"
    output:
        "references/mature/mature_mmu_renamed_dna.fa",
        "references/mature/mature_hsa_renamed_dna.fa"
    shell:
        """
        sed 's/U/T/g' {input[0]} > {output[0]}
        sed 's/U/T/g' {input[1]} > {output[1]}
        """


# ===================================== Construcción de índices =============================
#::::::::::::::::::::::::::::::::::bowtie::::::::::::::::::::::::::::::::::::::::
# MATURE (para miRNA):
rule mature_mmu_index:
    input:
        "references/mature/mature_mmu_renamed_dna.fa"
    output:
        "references/indexes/bowtie/mmu/mirbase_mmu"
    shell:
        """
        bowtie-build {input} {output}
        """
rule mature_hsa_index:
    input:
        "references/mature/mature_hsa_renamed_dna.fa"
    output:
        "references/indexes/bowtie/hsa/mirbase_hsa"
    shell:
        """
        bowtie-build {input} {output}
        """
# GENOMA
rule mmu_genome_index:
    input:
        "references/genomes/Mus_musculus.GRCm39.dna.primary_assembly.fa"
    output:
        "references/indexes/bowtie/mmu/bowtie_index_grcm39"
    shell:
        """
        bowtie-build {input} {output}
        """
rule hsa_genome_index:
    input:
        "references/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    output:
        "references/indexes/bowtie/hsa/bowtie_index_grch38"
    shell:
        """
        bowtie-build {input} {output}
        """
#::::::::::::::::::::::::::::::::::HISAT2::::::::::::::::::::::::::::::::::::::::

rule mmu_hisat2_index:
    input:
        "references/genomes/Mus_musculus.GRCm39.dna.primary_assembly.fa"
    output:
        "references/indexes/hisat2/mmu/grcm39_index"
    shell:
        """
        hisat2-build {input} {output}
        """
rule hsa_hisat2_index:
    input:
        "references/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    output:
        "references/indexes/hisat2/hsa/grch38_index"
    shell:
        """
        hisat2-build {input} {output}
        """

#::::::::::::::::::::::::::::::::::bowtie2 (ncRNA)::::::::::::::::::::::::::::::::::::::::
#NOTA: El índice de HISAT2 también funciona para ncRNA
#Fuentes: https://daehwankimlab.github.io/hisat2/
rule mmu_bowtie2_genome_index:
    input:
        "references/genomes/Mus_musculus.GRCm39.dna.primary_assembly.fa"
    output:
        "references/indexes/bowtie2/mmu/bowtie_index_grcm39"
    shell:
        """
        bowtie2-build {input} {output}
        """
rule hsa_bowtie2_genome_index:
    input:
        "references/genomes/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    output:
        "references/indexes/bowtie2/hsa/bowtie_index_grch38"
    shell:
        """
        bowtie2-build {input} {output}
        """

#=============================================Alineamiento========================================
#:::::::::::::::::::::::::::::::::::::: MiRDeep2 - miRNA :::::::::::::::::::::::::::::::::::::::::
rule align_mirna_paired:
    input:
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R1_val_1.fq.gz",
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R2_val_2.fq.gz"
    output:
    params:
        outdir=f"{DIR_MIRNA_PAIRED}/aligned"
    shell:
        """
        mapper.pl \
            {input}
            -g hsa
            -l 18
            -n -h -e -i -j -m
            -s #c-tollapsed
            -p references/indexes/bowtie_index_chmg39
            -t #arf
        """

####################################################################################################################################
#================================miRNA-Seq PAIRED===================================
rule trimgal_mirna:
    input:
        f"{DIR_MIRNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_MIRNA_PAIRED}/data/{{run}}_2.fastq"  
    output:
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R1_val_1.fq.gz",
        f"{DIR_MIRNA_PAIRED}/trimming/{{run}}_R2_val_2.fq.gz"
    params:
        outdir=f"{DIR_MIRNA_PAIRED}/trimming"
    shell:
        """
        trim_galore --small_rna --paired --length 17 --fastqc --gzip -o {params.outdir} {input[0]} {input[1]}
        """
#================================miRNA-Seq SINGLE=====================================
rule trimgal_mirna_single:
    input:
        f"{DIR_MIRNA_SINGLE}/data/{{run}}_1.fastq"
    output:
        f"{DIR_MIRNA_SINGLE}/trimming/{{run}}_trimmed.fq.gz"
    params:
        outdir=f"{DIR_MIRNA_SINGLE}/trimming"
    shell:
        """
        trim_galore --small_rna --length 17 --fastqc --gzip -o {params.outdir} {input}
        """
#:::::::::::::::::::::::::::::::::::::: HISAT2   - RNA   :::::::::::::::::::::::::::::::::::::::::
rule align_rna_paired:
    input:
        "references/indexes/hisat2/mmu/grcm39_index",
        f"{DIR_RNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_RNA_PAIRED}/data/{{run}}_2.fastq"

    output:
        f"{DIR_RNA_PAIRED}/results/{{run}}_summary.txt",
        f"{DIR_RNA_PAIRED }/aligned/{{run}}_sorted.bam"
    params:
        summary_dir=f"{DIR_RNA_PAIRED}/results"
    shell:
        """
        hisat2 -p 4 -x {input[0]} -1 {input[1]} -2 {input[2]} --summary-file {output[0]} | samtools sort -@ 4 -o {output[1]}
        """
rule align_rna_single:
    input:
        "references/indexes/hisat2/mmu/grcm39_index",
        f"{DIR_RNA_SINGLE}/data/{{run}}_1.fastq"

    output:
        f"{DIR_RNA_SINGLE}/results/{{run}}_summary.txt",
        f"{DIR_RNA_SINGLE}/aligned/{{run}}_sorted.bam"
    params:
        summary_dir=f"{DIR_RNA_SINGLE}/results"
    shell:
        """
        hisat2 -p 4 -x {input[0]} -U {input[1]} --summary-file {output[0]} | samtools sort -@ 4 -o {output[1]}
        """
#:::::::::::::::::::::::::::::::::::::: HISAT2   - ncRNA :::::::::::::::::::::::::::::::::::::::::
rule align_ncrna_paired:
    input:
        "references/indexes/hisat2/mmu/grcm39_index",
        f"{DIR_NCRNA_PAIRED}/data/{{run}}_1.fastq",
        f"{DIR_NCRNA_PAIRED}/data/{{run}}_2.fastq"

    output:
        f"{DIR_NCRNA_PAIRED}/results/{{run}}_summary.txt",
        f"{DIR_NCRNA_PAIRED }/aligned/{{run}}_sorted.bam"
    params:
        summary_dir=f"{DIR_NCRNA_PAIRED}/results"
    shell:
        """
        hisat2 -p 4 -x {input[0]} -1 {input[1]} -2 {input[2]} --summary-file {output[0]} | samtools sort -@ 4 -o {output[1]}
        """
rule align_ncrna_single:
    input:
        "references/indexes/hisat2/mmu/grcm39_index",
        f"{DIR_NCRNA_SINGLE}/data/{{run}}_1.fastq"

    output:
        f"{DIR_NCRNA_SINGLE}/results/{{run}}_summary.txt",
        f"{DIR_NCRNA_SINGLE}/aligned/{{run}}_sorted.bam"
    params:
        summary_dir=f"{DIR_NCRNA_SINGLE}/results"
    shell:
        """
        hisat2 -p 4 -x {input[0]} -U {input[1]} --summary-file {output[0]} | samtools sort -@ 4 -o {output[1]}
        """
#regla para verificar si el formato es fastq o 

#Regla para layouts PAIRED
# rule download_paired:
#     output:
#         fq1="Pipeline/Projects/PAIRED/{organism}/{bioproject}/{run}/raw_data/{run}_1.fastq.gz",
#         fq2="Pipeline/Projects/PAIRED/{organism}/{bioproject}/{run}/raw_data/{run}_2.fastq.gz"
#     shell:
#         r"""
#         echo "=== Descargando paired-end {wildcards.run} ==="
#         mkdir -p Pipeline/Projects/PAIRED/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/raw_data
        
#         prefetch {wildcards.run} --max-size 100G --progress --output-directory Pipeline/tmp_sra
#         fasterq-dump Pipeline/tmp_sra/{wildcards.run}.sra \
#             --outdir Pipeline/Projects/PAIRED/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/raw_data \
#             --threads 4 --temp /home/lab-biomed/tmp

        
#         gzip Pipeline/Projects/PAIRED/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/raw_data/{wildcards.run}_1.fastq
#         gzip Pipeline/Projects/PAIRED/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/raw_data/{wildcards.run}_2.fastq
#         """


#Regla para layouts SINGLE

# rule obtain_genomes:
#     input:
#         "config/samples_config.yaml"
#     output:
#         expand("db/genomes/{organism}", organism=unique_organisms()),
#         "txt/genomas.txt"
#     params:
#         organisms=unique_organisms()
#     shell:
#         r"""
#         echo "======== Obteniendo genomas ========
#         for org in {params.organisms}; do
#             mkdir -p db/genomes/$org
#             touch txt/genomas.txt
#             echo $org >> txt/genomas.txt
#         done
#         """
# rule download_genomes:
#     input:
#         "txt/genomas.txt"
#     output:
#         expand("db/genomes/{organism}/{organism}.fa.gz", organism=unique_organisms())
#     script:
#         "scripts/download_genomes.py"

# #========================================= PIPELINE PARA SINGLES ================================================

# rule qc_single:
#     input:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/raw_data/{run}_1.fastq.gz"
#     output:
#         expand("Pipeline/SINGLE/{organism}/{bioproject}/{run}/QC/{run}_1_fastqc.{ext}",
#            ext=["html", "zip"])
#     shell:
#         """
#         echo "####################### Control de Calidad ##############################"
#         fastqc {input} -o Pipeline/SINGLE/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/QC/
#         """
# rule multiqc_single:
#     input:
#         expand("Pipeline/SINGLE/{organism}/{bioproject}/{run}/QC/{run}_1_fastqc.{ext}",
#            ext=["html", "zip"])
#     output:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/QC/multiqc_report.html"
#     shell:
#         """
#         echo "####################### Generando reporte MultiQC ##############################"
#         multiqc Pipeline/SINGLE/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/QC/ -o Pipeline/SINGLE/{wildcards.organism}/{wildcards.bioproject}/{wildcards.run}/QC/
#         """
# rule trim_single:
#     input:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/raw_data/{run}_1.fastq.gz"
#     output:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Trimm/{run}_1.trimmed.fastq.gz"
#     shell:
#         """
#         echo "####################### Recortando secuencias ##############################"
#         cutadapt -m 17 -o {output} {input}
#         """
# ruta_contaminantes_single= "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/contaminants"
# rule contaminants_file_maker:
#     input:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Trimm/{run}_1.trimmed.fastq.gz"

#     output:
#         ruta_contaminantes_single + "/contaminants.fa"
#     shell:
#         """
#         echo "####################### Creando archivo de secuencias contaminantes ##############################"
#         mkdir -p {ruta_contaminantes_single}/cont_temp
#         #Obtención de los archivos RNA, primero se descargan los índices y posteriormente se extraen los archivos fasta
        
#         wget -O {ruta_contaminantes_single}/cont_temp/index.html https://ftp.ncbi.nlm.nih.gov/refseq/M_musculus/mRNA_Prot/
#         grep -oP 'mouse\.\d+\.rna\.fna\.gz' {ruta_contaminantes_single}/cont_temp/index.html | sort -u > {ruta_contaminantes_single}/cont_temp/files.txt
#         BASE_URL="https://ftp.ncbi.nlm.nih.gov/refseq/M_musculus/mRNA_Prot"
#         while read FILE; do
#             wget -P {ruta_contaminantes_single}/cont_temp "$BASE_URL/$FILE"
#         done < {ruta_contaminantes_single}/cont_temp/files.txt
        
#         #Obtención de los archivos de trnas
#         wget -O {ruta_contaminantes_single}/cont_temp/trnas.fa https://gtrnadb.org/genomes/eukaryota/Mmusc39/mm39-tRNAs.fa

#         #Obtención de los archivos de ncrnas
#         wget -O {ruta_contaminantes_single}/cont_temp/ncrnas.fa.gz https://ftp.ensembl.org/pub/release-110/fasta/mus_musculus/ncrna/Mus_musculus.GRCm39.ncrna.fa.gz

#         #Obtención de phix
#         curl -L -o {ruta_contaminantes_single}/cont_temp/phix.fa "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?id=9626372&db=nuccore&report=fasta&retmode=text"

#         #Obtención de univec (vectores comunes de laboratorio)
#         wget -O {ruta_contaminantes_single}/cont_temp/univec.fa https://ftp.ncbi.nlm.nih.gov/pub/UniVec/UniVec_Core

#         #Descompresión de archivos que lo requieren
#         gunzip -f {ruta_contaminantes_single}/cont_temp/*.rna.fna.gz
#         gunzip -f {ruta_contaminantes_single}/cont_temp/ncrnas.fa.gz
#         #Extracción de secuencias ribosomales desde los ref seq
#         cat {ruta_contaminantes_single}/cont_temp/mouse.*.rna.fna | grep -A1 -E "18S|28S|5\.8S|5S|rRNA" > {ruta_contaminantes_single}/cont_temp/mouse_rRNA.fa

#         #Concatenación de todas las secuencias contaminantes en un solo archivo
#         cat {ruta_contaminantes_single}/cont_temp/mouse_rRNA.fa {ruta_contaminantes_single}/cont_temp/trnas.fa {ruta_contaminantes_single}/cont_temp/ncrnas.fa {ruta_contaminantes_single}/cont_temp/phix.fa {ruta_contaminantes_single}/cont_temp/univec.fa > {output}

#         #Limpieza de archivos temporales
#         rm -r {ruta_contaminantes_single}/cont_temp

#         """
# rule build_contaminant_index_single:
#     input:
#         ruta_contaminantes_single + "/contaminants.fa"
#     output:
#         expand("Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/contaminants/contaminants_index.{ext}", ext=["1.ebwt","2.ebwt","3.ebwt","4.ebwt","rev.1.ebwt","rev.2.ebwt"])
#     shell:
#         """
#         echo "####################### Creando Index de contaminantes ##############################"
#         bowtie-build {input} Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/contaminants/contaminants_index
#         """
# rule filtering:
#     input:
#         fastq = "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Trimm/{run}_1.trimmed.fastq.gz",
#         index = expand("Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/contaminants/contaminants_index.{ext}", ext=["1.ebwt","2.ebwt","3.ebwt","4.ebwt","rev.1.ebwt","rev.2.ebwt"])
#     output:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/{run}_1.nocontam.fastq"
#     shell:
#         """
#         echo "####################### Filtrando secuencias contaminantes ##############################"
#         set -x
#         gunzip -c {input.fastq} | \
#             bowtie -v 1 -p 4 --un {output} -q \
#             Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/contaminants/contaminants_index \
#             -
#         """
# rule fix_genome_headers:
#     input:
#         "data/genomes/Mus_musculus/Mus_musculus.GRCm39.fa"
#     output:
#         "data/genomes/Mus_musculus/Mus_musculus.GRCm39.renamed.fa"
#     shell:
#         """
#         echo "####################### Corrigiendo encabezados del genoma ##############################"
#         sed -E 's/^>([0-9XYM]+)[[:space:]].*/>chr\1/' {input} > {output}
#         """
# rule mature_hairpin_download:
#     input:
#         "data/genomes/Mus_musculus/Mus_musculus.GRCm39.renamed.fa"
#     output:
#         mature = "data/genomes/Mus_musculus/mature_mmu.fa",
#         hairpin = "data/genomes/Mus_musculus/hairpin_mmu.fa"
    
#     shell:
#         """
#         echo "####################### Detección y cuantificación de miRNAs ##############################"
#         wget -O data/genomes/Mus_musculus/mature.fa https://mirbase.org/download/mature.fa
#         wget -O data/genomes/Mus_musculus/hairpin.fa https://mirbase.org/download/hairpin.fa
#         #Filtrado de secuencias de mmu
#         grep -A1 "mmu-" data/genomes/Mus_musculus/mature.fa > data/genomes/Mus_musculus/mature_mmu.fa
#         grep -A1 "mmu-" data/genomes/Mus_musculus/hairpin.fa > data/genomes/Mus_musculus/hairpin_mmu.fa
#         """

# rule fix_mature_hairpin_headers:
#     input:
#         mature="data/genomes/Mus_musculus/mature_mmu.fa",
#         hairpin="data/genomes/Mus_musculus/hairpin_mmu.fa"
#     output:
#         mature_fixed="data/genomes/Mus_musculus/mature_mmu.fixed.fa",
#         hairpin_fixed="data/genomes/Mus_musculus/hairpin_mmu.fixed.fa"
#     shell:
#         """
#         echo "##### Corrigiendo headers y limpiando secuencias #####"

#         # limpiar mature
#         awk '
#             /^>/ {{
#                 gsub(/ .*/, "", $0);   # quitar espacios en header
#                 print;
#                 next;
#             }}
#             {{
#                 seq=$0;
#                 gsub(/[^ACGTUNacgtun]/, "", seq);   # eliminar caracteres invalidos
#                 if (length(seq) > 0) print seq;    # no imprimir secuencias vacías
#             }}
#         ' {input.mature} > {output.mature_fixed}

#         # limpiar hairpin
#         awk '
#             /^>/ {{
#                 gsub(/ .*/, "", $0);
#                 print;
#                 next;
#             }}
#             {{
#                 seq=$0;
#                 gsub(/[^ACGTUNacgtun]/, "", seq);
#                 if (length(seq) > 0) print seq;
#             }}
#         ' {input.hairpin} > {output.hairpin_fixed}
#         """
# rule index_genome:
#     input:
#         "genomes/Mus_musculus/Mus_musculus.GRCm39.renamed.fa"
#     output:
#         expand("genomes/mm39/mm39.{suffix}", suffix=["1.ebwt","2.ebwt","3.ebwt","4.ebwt","rev.1.ebwt","rev.2.ebwt"])
#     shell:
#         """
#         echo "####################### Creando Index del genoma ##############################"
#         bowtie-build genomes/Mus_musculus/Mus_musculus.GRCm39.renamed.fa genomes/mm39/mm39
#         """

# rule collapsing:
#     input:
#         fastq="Pipeline/SINGLE/{organism}/{bioproject}/{run}/Filtering/{run}_1.nocontam.fastq",
#         index_files=expand(
#             "genomes/Mus_musculus/mm39.{suffix}",
#             suffix=["1.ebwt","2.ebwt","3.ebwt","4.ebwt","rev.1.ebwt","rev.2.ebwt"]
#         )
#     params:
#         index_prefix="genomes/mm39/mm39"
#     output:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Collapsing/{run}_1.collapsed.fa",
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Collapsing/{run}_1.arf"

#     shell:
#         """
#         echo "####################### Colapso y mapeo de secuencias ##############################"
#         set -x
#         mapper.pl {input.fastq} -d -e -h -l 18 \
#             -s {output[0]} \
#             -p {params.index_prefix} \
#             -t {output[1]}

#         """   
# rule mirdeep_quantification:
#     input:
#         collapsed_fa="Pipeline/SINGLE/{organism}/{bioproject}/{run}/Collapsing/{run}_1.collapsed.fa",
#         arf="Pipeline/SINGLE/{organism}/{bioproject}/{run}/Collapsing/{run}_1.arf",
#         genome_fa="genomes/Mus_musculus/Mus_musculus.GRCm39.renamed.fa",
#         mature_mmu="Pipeline/SINGLE/{organism}/{bioproject}/{run}/Quantification/mature_mmu.fixed.fa",
#         hairpin_mmu="Pipeline/SINGLE/{organism}/{bioproject}/{run}/Quantification/hairpin_mmu.fixed.fa"
#     output:
#         "Pipeline/SINGLE/{organism}/{bioproject}/{run}/Quantification/mirdeep_results.csv"
#     shell:
#         """
#         echo "####################### Cuantificación de miRNAs con miRDeep2 ##############################"
#         outdir=Pipeline/SINGLE/{organism}/{bioproject}/{run}/Quantification/mirdeep_output
#         mkdir -p $outdir
#         miRDeep2.pl \
#         {input.collapsed_fa} \
#         {input.genome_fa} \
#         {input.arf} \
#         {input.mature_mmu} \
#         none \
#         {input.hairpin_mmu} \
#         -t mmu \
#         > $outdir/mirdeep2_output.txt
#         cp $outdir/result_*.csv {output}
#         """ 
# rule control:
#     input:
#         "data/metadata_microglia.tsv"
#     output:
#         "txt/srr_microglia.txt"
#     script:
        
# rule filtro_microglia:
#     input:
#         "data/metscriptsadata.tsv",
#         "db/DB_Microglial_exosomes_literature.xlsx"
#     log:
#         "logs/filtro_microglia.log"
#     output:
#         "data/metadata_microglia.tsv"
    
#     script:
#         "scripts/Filter_Microglia.py"
        
# rule filtro_control:
#     input:
#         "data/metadata_microglia.tsv"
#     log:
#         "logs/filtro_control.log"
#     output:
#         "data/metadata_microglia_control.tsv"
#     script:
#         "scripts/Filter_control.py"

# rule dir_proy:
#     input:
#         "data/metadata_microglia.tsv"
#     output:
#         "txt/proyectosACC.txt"
#     script:
#         "scripts/script_list.py"

        
    