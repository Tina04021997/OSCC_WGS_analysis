from SigProfilerAssignment import Analyzer as Analyze

if __name__ == "__main__":
    Analyze.decompose_fit(
        samples="/path/to/OSCC_project/Mutational_signature/SBS288/SBS288_concatenated_OSCC.all",       # sample mutation count matrix (SBS288)
        output="./OSCC_decompose_fit_v3.6",             # output folder (created if missing)
        signatures="/path/to/OSCC_project/Mutational_signature/output_extractor_OSCC_SBS288_30sig/SBS288/All_Solutions/SBS288_16_Signatures/Signatures/SBS288_S16_Signatures.txt",   # the 16 de novo signatures
        input_type="matrix",
        context_type="288",
        genome_build="GRCh38",        # change to "GRCh37" if the data is hg19
        cosmic_version=3.6,
        exome=False,                  # set True for whole-exome data
        exclude_signature_subgroups=[
            "Artifact_signatures",
            "Lymphoid_signatures",
            "Colibactin_signatures",
            "Treatment_signatures",  
            "POL_deficiency_signatures",
            "BER_deficiency_signatures",
        ],
        make_plots=True,
        export_probabilities=True,
        verbose=False,
    )
