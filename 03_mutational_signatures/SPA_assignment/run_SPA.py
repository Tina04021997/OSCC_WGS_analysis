#Version 1: de novo assignment (activities of SBS288A to SBS288P per sample)

from SigProfilerAssignment import Analyzer as Analyze

samples = "/path/to/OSCC_project/Mutational_signature/SBS288/SBS288_concatenated_OSCC.all"
denovo  = "/path/to/OSCC_project/Mutational_signature/output_extractor_OSCC_SBS288_30sig/SBS288/All_Solutions/SBS288_16_Signatures/Signatures/SBS288_S16_Signatures.txt"

Analyze.denovo_fit(
    samples=samples,
    output="./SBS288_OSCC_S16_denovo_fit",
    input_type="matrix",
    signatures=denovo,
    collapse_to_SBS96=False,     # stay in 288 channels
    genome_build="GRCh38",
    make_plots=True,
)

#Version 2: COSMIC assignment (de novo signatures decomposed into COSMIC SBS96, then assigned per sample)

from SigProfilerAssignment import Analyzer as Analyze

samples = "/path/to/OSCC_project/Mutational_signature/SBS288/SBS288_concatenated_OSCC.all"
denovo  = "/path/to/OSCC_project/Mutational_signature/output_extractor_OSCC_SBS288_30sig/SBS288/All_Solutions/SBS288_16_Signatures/Signatures/SBS288_S16_Signatures.txt"

Analyze.decompose_fit(
    samples=samples,
    output="./SBS288_OSCC_S16_cosmic_fit",
    input_type="matrix",
    signatures=denovo,
    collapse_to_SBS96=True,      # collapse 288 -> 96 to match built-in COSMIC
    cosmic_version=3.6,
    genome_build="GRCh38",
    make_plots=True,
)