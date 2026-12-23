// Ensembl GTF (gene models for VEP) and NCBI's MANE summary (ENST -> NM_ mapping)
process DOWNLOAD_ANNOTATION {
    label 'download'

    input:
    val ensembl_release
    val mane_release

    output:
    path "Homo_sapiens.GRCh38.${ensembl_release}.gtf.gz", emit: gtf
    path "MANE.GRCh38.v${mane_release}.summary.txt.gz",   emit: mane

    script:
    """
    curl -fsSL -O https://ftp.ensembl.org/pub/release-${ensembl_release}/gtf/homo_sapiens/Homo_sapiens.GRCh38.${ensembl_release}.gtf.gz
    curl -fsSL -O https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_${mane_release}/MANE.GRCh38.v${mane_release}.summary.txt.gz
    gzip -t *.gz
    """
}
