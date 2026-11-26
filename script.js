// ============================================================
// DNA / RNA SEQUENCE ANALYZER
// Client-Side Bioinformatics Tool
// Automatic DNA / RNA Detection
// ============================================================


// ============================================================
// DOM ELEMENTS
// ============================================================

const sequenceInput =
    document.getElementById("sequenceInput");

const analyzeBtn =
    document.getElementById("analyzeBtn");

const clearBtn =
    document.getElementById("clearBtn");

const fastaFile =
    document.getElementById("fastaFile");

const results =
    document.getElementById("results");

const errorMessage =
    document.getElementById("errorMessage");

const loadingMessage =
    document.getElementById("loadingMessage");


// ============================================================
// RESULT ELEMENTS
// ============================================================

const sequenceType =
    document.getElementById("sequenceType");

const sequenceLength =
    document.getElementById("sequenceLength");

const gcContent =
    document.getElementById("gcContent");

const atContent =
    document.getElementById("atContent");

const countA =
    document.getElementById("countA");

const countT =
    document.getElementById("countT");

const countU =
    document.getElementById("countU");

const countG =
    document.getElementById("countG");

const countC =
    document.getElementById("countC");

const gcCount =
    document.getElementById("gcCount");

const atCount =
    document.getElementById("atCount");

const ambiguousCount =
    document.getElementById("ambiguousCount");

const codonCount =
    document.getElementById("codonCount");

const gcSkew =
    document.getElementById("gcSkew");

const atSkew =
    document.getElementById("atSkew");

const complement =
    document.getElementById("complement");

const reverse =
    document.getElementById("reverse");

const reverseComplement =
    document.getElementById("reverseComplement");

const dnaToRna =
    document.getElementById("dnaToRna");

const rnaToDna =
    document.getElementById("rnaToDna");

const codonResult =
    document.getElementById("codonResult");

const translationResult =
    document.getElementById("translationResult");

const startCodonCount =
    document.getElementById("startCodonCount");

const stopCodonCount =
    document.getElementById("stopCodonCount");

const orfResults =
    document.getElementById("orfResults");

const codonUsageResult =
    document.getElementById("codonUsageResult");

const motifInput =
    document.getElementById("motifInput");

const motifBtn =
    document.getElementById("motifBtn");

const motifResult =
    document.getElementById("motifResult");

const tmResult =
    document.getElementById("tmResult");


// ============================================================
// CHART VARIABLES
// ============================================================

let nucleotideChart = null;

let contentChart = null;


// ============================================================
// GLOBAL ANALYSIS DATA
// ============================================================

let currentAnalysis = null;


// ============================================================
// IUPAC DNA CODES
// ============================================================

const IUPAC_DNA = {

    A: ["A"],
    C: ["C"],
    G: ["G"],
    T: ["T"],

    R: ["A", "G"],
    Y: ["C", "T"],
    S: ["G", "C"],
    W: ["A", "T"],
    K: ["G", "T"],
    M: ["A", "C"],

    B: ["C", "G", "T"],
    D: ["A", "G", "T"],
    H: ["A", "C", "T"],
    V: ["A", "C", "G"],

    N: ["A", "C", "G", "T"]

};


// ============================================================
// IUPAC RNA CODES
// ============================================================

const IUPAC_RNA = {

    A: ["A"],
    C: ["C"],
    G: ["G"],
    U: ["U"],

    R: ["A", "G"],
    Y: ["C", "U"],
    S: ["G", "C"],
    W: ["A", "U"],
    K: ["G", "U"],
    M: ["A", "C"],

    B: ["C", "G", "U"],
    D: ["A", "G", "U"],
    H: ["A", "C", "U"],
    V: ["A", "C", "G"],

    N: ["A", "C", "G", "U"]

};


// ============================================================
// DNA COMPLEMENT
// ============================================================

const IUPAC_COMPLEMENT = {

    A: "T",
    T: "A",
    C: "G",
    G: "C",

    R: "Y",
    Y: "R",
    S: "S",
    W: "W",
    K: "M",
    M: "K",

    B: "V",
    V: "B",
    D: "H",
    H: "D",
    N: "N"

};


// ============================================================
// RNA COMPLEMENT
// ============================================================

const IUPAC_RNA_COMPLEMENT = {

    A: "U",
    U: "A",
    C: "G",
    G: "C",

    R: "Y",
    Y: "R",
    S: "S",
    W: "W",
    K: "M",
    M: "K",

    B: "V",
    V: "B",
    D: "H",
    H: "D",
    N: "N"

};


// ============================================================
// CODON TABLE
// ============================================================

const CODON_TABLE = {

    F: [
        "TTT",
        "TTC"
    ],

    L: [
        "TTA",
        "TTG",
        "CTT",
        "CTC",
        "CTA",
        "CTG"
    ],

    I: [
        "ATT",
        "ATC",
        "ATA"
    ],

    M: [
        "ATG"
    ],

    V: [
        "GTT",
        "GTC",
        "GTA",
        "GTG"
    ],

    S: [
        "TCT",
        "TCC",
        "TCA",
        "TCG",
        "AGT",
        "AGC"
    ],

    P: [
        "CCT",
        "CCC",
        "CCA",
        "CCG"
    ],

    T: [
        "ACT",
        "ACC",
        "ACA",
        "ACG"
    ],

    A: [
        "GCT",
        "GCC",
        "GCA",
        "GCG"
    ],

    Y: [
        "TAT",
        "TAC"
    ],

    H: [
        "CAT",
        "CAC"
    ],

    Q: [
        "CAA",
        "CAG"
    ],

    N: [
        "AAT",
        "AAC"
    ],

    K: [
        "AAA",
        "AAG"
    ],

    D: [
        "GAT",
        "GAC"
    ],

    E: [
        "GAA",
        "GAG"
    ],

    C: [
        "TGT",
        "TGC"
    ],

    W: [
        "TGG"
    ],

    R: [
        "CGT",
        "CGC",
        "CGA",
        "CGG",
        "AGA",
        "AGG"
    ],

    G: [
        "GGT",
        "GGC",
        "GGA",
        "GGG"
    ],

    "*": [
        "TAA",
        "TAG",
        "TGA"
    ]

};


// ============================================================
// CREATE CODON LOOKUP
// ============================================================

const CODON_LOOKUP = {};

Object.entries(
    CODON_TABLE
).forEach(
    ([aminoAcid, codons]) => {

        codons.forEach(
            codon => {

                CODON_LOOKUP[codon] =
                    aminoAcid;

            }
        );

    }
);


// ============================================================
// FASTA PARSER
// ============================================================

function parseFASTA(input) {

    const lines =
        input
            .replace(/\r/g, "")
            .split("\n");

    const headers = [];

    const sequenceLines = [];

    for (const line of lines) {

        const trimmed =
            line.trim();

        if (!trimmed) {

            continue;

        }

        if (
            trimmed.startsWith(">")
        ) {

            headers.push(
                trimmed
                    .substring(1)
                    .trim()
            );

        } else {

            sequenceLines.push(
                trimmed
            );

        }

    }

    return {

        header:
            headers.length > 0
                ? headers[0]
                : "",

        sequence:
            sequenceLines.join("")

    };

}


// ============================================================
// NORMALIZE INPUT
// ============================================================

function normalizeInput(input) {

    const hasFASTAHeader =
        /^\s*>/m.test(input);

    if (hasFASTAHeader) {

        return parseFASTA(input);

    }

    return {

        header: "",

        sequence:
            input.replace(/\s/g, "")

    };

}


// ============================================================
// GET SELECTED TYPE
// ============================================================

function getSelectedType() {

    const selected =
        document.querySelector(
            'input[name="sequenceTypeMode"]:checked'
        );

    return selected
        ? selected.value
        : "auto";

}


// ============================================================
// AUTOMATIC DNA / RNA DETECTION
// ============================================================

function detectSequenceType(sequence) {

    const hasT =
        sequence.includes("T");

    const hasU =
        sequence.includes("U");


    // Both T and U cannot normally
    // exist together in a pure sequence.

    if (
        hasT &&
        hasU
    ) {

        return {

            type: "UNKNOWN",

            valid: false,

            message:
                "The sequence contains both T and U. It cannot be automatically classified as pure DNA or RNA."

        };

    }


    // U is a strong indicator of RNA.

    if (hasU) {

        return {

            type: "RNA",

            valid: true

        };

    }


    // T is a strong indicator of DNA.

    if (hasT) {

        return {

            type: "DNA",

            valid: true

        };

    }


    // If neither T nor U exists,
    // the sequence contains only A/C/G
    // or ambiguous IUPAC bases.
    //
    // In this situation we use DNA as
    // the default biological interpretation.

    return {

        type: "DNA",

        valid: true

    };

}


// ============================================================
// VALIDATE DNA / RNA SEQUENCE
// ============================================================

function validateSequence(
    sequence,
    selectedType
) {

    // --------------------------------------------------------
    // LENGTH
    // --------------------------------------------------------

    if (
        sequence.length !== 32
    ) {

        return {

            valid: false,

            message:
                `Invalid sequence length. The sequence must contain exactly 32 nucleotides. Current length: ${sequence.length}.`

        };

    }


    // --------------------------------------------------------
    // AUTO DETECTION
    // --------------------------------------------------------

    let detectedType;


    if (
        selectedType === "auto"
    ) {

        const detection =
            detectSequenceType(
                sequence
            );


        if (
            !detection.valid
        ) {

            return detection;

        }


        detectedType =
            detection.type;

    }


    // --------------------------------------------------------
    // MANUAL MODE
    // --------------------------------------------------------

    else if (
        selectedType === "dna"
    ) {

        detectedType =
            "DNA";

    }

    else if (
        selectedType === "rna"
    ) {

        detectedType =
            "RNA";

    }

    else {

        detectedType =
            "DNA";

    }


    // --------------------------------------------------------
    // VALID ALPHABET
    // --------------------------------------------------------

    const alphabet =
        detectedType === "RNA"
            ? /^[ACGURYSWKMBDHVN]+$/
            : /^[ACGTRYSWKMBDHVN]+$/;


    if (
        !alphabet.test(sequence)
    ) {

        return {

            valid: false,

            message:
                `Invalid ${detectedType} sequence. Please use valid nucleotide and IUPAC ambiguity codes.`

        };

    }


    // --------------------------------------------------------
    // MANUAL DNA CHECK
    // --------------------------------------------------------

    if (
        selectedType === "dna" &&
        sequence.includes("U")
    ) {

        return {

            valid: false,

            message:
                "DNA mode was selected, but the sequence contains U. Please select RNA or Auto mode."

        };

    }


    // --------------------------------------------------------
    // MANUAL RNA CHECK
    // --------------------------------------------------------

    if (
        selectedType === "rna" &&
        sequence.includes("T")
    ) {

        return {

            valid: false,

            message:
                "RNA mode was selected, but the sequence contains T. Please select DNA or Auto mode."

        };

    }


    return {

        valid: true,

        type:
            detectedType

    };

}


// ============================================================
// COUNT CHARACTER
// ============================================================

function countCharacter(
    sequence,
    character
) {

    let count = 0;

    for (
        let i = 0;
        i < sequence.length;
        i++
    ) {

        if (
            sequence[i] === character
        ) {

            count++;

        }

    }

    return count;

}


// ============================================================
// GET AMBIGUOUS COUNT
// ============================================================

function getAmbiguousCount(
    sequence
) {

    let count = 0;

    const standardDNA =
        ["A", "C", "G", "T"];

    const standardRNA =
        ["A", "C", "G", "U"];


    for (
        const nucleotide of sequence
    ) {

        if (
            !standardDNA.includes(
                nucleotide
            ) &&
            !standardRNA.includes(
                nucleotide
            )
        ) {

            count++;

        }

    }

    return count;

}


// ============================================================
// COMPLEMENT
// ============================================================

function getComplement(
    sequence,
    type
) {

    const map =
        type === "RNA"
            ? IUPAC_RNA_COMPLEMENT
            : IUPAC_COMPLEMENT;

    let result = "";

    for (
        const nucleotide of sequence
    ) {

        result +=
            map[nucleotide] || "N";

    }

    return result;

}


// ============================================================
// TRANSLATE CODON
// ============================================================

function translateCodon(
    codon
) {

    codon =
        codon.replace(
            /U/g,
            "T"
        );


    if (
        CODON_LOOKUP[codon]
    ) {

        return CODON_LOOKUP[codon];

    }


    return "X";

}


// ============================================================
// TRANSLATION
// ============================================================

function translateSequence(
    sequence
) {

    const dnaSequence =
        sequence.replace(
            /U/g,
            "T"
        );

    let protein = "";

    let startCount = 0;

    let stopCount = 0;


    for (
        let i = 0;
        i + 2 < dnaSequence.length;
        i += 3
    ) {

        const codon =
            dnaSequence.substring(
                i,
                i + 3
            );


        const aminoAcid =
            translateCodon(
                codon
            );


        protein +=
            aminoAcid;


        if (
            codon === "ATG"
        ) {

            startCount++;

        }


        if (
            codon === "TAA" ||
            codon === "TAG" ||
            codon === "TGA"
        ) {

            stopCount++;

        }

    }


    return {

        protein,

        startCount,

        stopCount

    };

}


// ============================================================
// ORF DETECTION
// ============================================================

function detectORFs(
    sequence
) {

    const dna =
        sequence.replace(
            /U/g,
            "T"
        );

    const orfs = [];

    const maxORFs = 1000;


    for (
        let frame = 0;
        frame < 3;
        frame++
    ) {

        for (
            let i = frame;
            i + 2 < dna.length;
            i += 3
        ) {

            const codon =
                dna.substring(
                    i,
                    i + 3
                );


            if (
                codon !== "ATG"
            ) {

                continue;

            }


            for (
                let j = i + 3;
                j + 2 < dna.length;
                j += 3
            ) {

                const stop =
                    dna.substring(
                        j,
                        j + 3
                    );


                if (
                    stop === "TAA" ||
                    stop === "TAG" ||
                    stop === "TGA"
                ) {

                    const orfSequence =
                        dna.substring(
                            i,
                            j + 3
                        );


                    const translation =
                        translateSequence(
                            orfSequence
                        );


                    orfs.push({

                        frame:
                            frame + 1,

                        start:
                            i + 1,

                        end:
                            j + 3,

                        length:
                            orfSequence.length,

                        protein:
                            translation.protein

                    });


                    break;

                }

            }


            if (
                orfs.length >= maxORFs
            ) {

                return orfs;

            }

        }

    }


    return orfs;

}


// ============================================================
// CODON USAGE
// ============================================================

function calculateCodonUsage(
    sequence
) {

    const dna =
        sequence.replace(
            /U/g,
            "T"
        );

    const usage = {};


    for (
        const codon of Object.keys(
            CODON_LOOKUP
        )
    ) {

        usage[codon] = 0;

    }


    for (
        let i = 0;
        i + 2 < dna.length;
        i += 3
    ) {

        const codon =
            dna.substring(
                i,
                i + 3
            );


        if (
            usage[codon] !== undefined
        ) {

            usage[codon]++;

        }

    }


    return usage;

}


// ============================================================
// MOTIF SEARCH
// ============================================================

function motifMatches(
    sequence,
    motif,
    type
) {

    const normalizedSequence =
        type === "RNA"
            ? sequence
            : sequence.replace(
                /T/g,
                "U"
            );


    const pattern =
        motif
            .toUpperCase();


    const matches = [];


    const iupac =
        type === "RNA"
            ? IUPAC_RNA
            : IUPAC_DNA;


    for (
        let i = 0;
        i <= normalizedSequence.length - pattern.length;
        i++
    ) {

        let matched = true;


        for (
            let j = 0;
            j < pattern.length;
            j++
        ) {

            const code =
                pattern[j];


            const allowed =
                iupac[code];


            if (!allowed) {

                matched = false;

                break;

            }


            if (
                !allowed.includes(
                    normalizedSequence[i + j]
                )
            ) {

                matched = false;

                break;

            }

        }


        if (matched) {

            matches.push(
                i + 1
            );

        }

    }


    return matches;

}


// ============================================================
// TM CALCULATION
// ============================================================

function calculateTm(
    sequence
) {

    const dna =
        sequence.replace(
            /U/g,
            "T"
        );


    const length =
        dna.length;


    if (
        length === 0
    ) {

        return 0;

    }


    const A =
        countCharacter(
            dna,
            "A"
        );

    const T =
        countCharacter(
            dna,
            "T"
        );

    const G =
        countCharacter(
            dna,
            "G"
        );

    const C =
        countCharacter(
            dna,
            "C"
        );


    // Wallace rule

    if (
        length <= 13
    ) {

        return (
            2 * (A + T) +
            4 * (G + C)
        );

    }


    // Basic approximation

    return (
        64.9 +
        41 *
        (
            (G + C) -
            16.4
        ) /
        length
    );

}


// ============================================================
// SAFE DISPLAY
// ============================================================

function displaySequence(
    sequence,
    maxLength = 12000
) {

    if (
        sequence.length <= maxLength
    ) {

        return sequence;

    }


    return (
        sequence.substring(
            0,
            maxLength
        ) +
        "\n\n...[sequence truncated for display]...\n\n" +
        `Total length: ${sequence.length}`
    );

}


// ============================================================
// ANALYZE SEQUENCE
// ============================================================

function analyzeSequence() {

    const rawInput =
        sequenceInput.value;


    errorMessage.textContent =
        "";


    if (
        !rawInput.trim()
    ) {

        results.classList.add(
            "hidden"
        );

        errorMessage.textContent =
            "Please enter a DNA or RNA sequence or FASTA file.";

        return;

    }


    // ========================================================
    // NORMALIZE
    // ========================================================

    const parsed =
        normalizeInput(
            rawInput
        );


    let sequence =
        parsed.sequence
            .toUpperCase();


    const selectedType =
        getSelectedType();


    // IMPORTANT:
    // Do NOT remove invalid letters here.
    // We need validation to catch them.

    sequence =
        sequence.replace(
            /\s/g,
            ""
        );


    if (
        !sequence.length
    ) {

        results.classList.add(
            "hidden"
        );

        errorMessage.textContent =
            "No valid sequence was found.";

        return;

    }


    // ========================================================
    // VALIDATE + AUTO DETECT
    // ========================================================

    const validation =
        validateSequence(
            sequence,
            selectedType
        );


    if (
        !validation.valid
    ) {

        results.classList.add(
            "hidden"
        );

        errorMessage.textContent =
            validation.message ||
            "Invalid nucleotide sequence.";

        return;

    }


    const type =
        validation.type;


    // ========================================================
    // COUNTS
    // ========================================================

    const A =
        countCharacter(
            sequence,
            "A"
        );

    const T =
        countCharacter(
            sequence,
            "T"
        );

    const U =
        countCharacter(
            sequence,
            "U"
        );

    const G =
        countCharacter(
            sequence,
            "G"
        );

    const C =
        countCharacter(
            sequence,
            "C"
        );


    const length =
        sequence.length;


    // ========================================================
    // CONTENT
    // ========================================================

    const gc =
        ((G + C) / length) *
        100;


    const at =
        ((A + T + U) / length) *
        100;


    const ambiguous =
        getAmbiguousCount(
            sequence
        );


    // ========================================================
    // SKEW
    // ========================================================

    const gcSkewValue =
        G + C > 0
            ? (G - C) /
              (G + C)
            : 0;


    const atBase =
        type === "RNA"
            ? U
            : T;


    const atSkewValue =
        A + atBase > 0
            ? (A - atBase) /
              (A + atBase)
            : 0;


    // ========================================================
    // COMPLEMENT
    // ========================================================

    const comp =
        getComplement(
            sequence,
            type
        );


    // ========================================================
    // REVERSE
    // ========================================================

    const reversed =
        sequence
            .split("")
            .reverse()
            .join("");


    // ========================================================
    // REVERSE COMPLEMENT
    // ========================================================

    const revComp =
        comp
            .split("")
            .reverse()
            .join("");


    // ========================================================
    // DNA / RNA CONVERSION
    // ========================================================

    let dnaRNA =
        "";

    let rnaDNA =
        "";


    if (
        type === "DNA"
    ) {

        dnaRNA =
            sequence.replace(
                /T/g,
                "U"
            );

        rnaDNA =
            "Not applicable — input is DNA.";

    }

    else {

        dnaRNA =
            "Not applicable — input is RNA.";

        rnaDNA =
            sequence.replace(
                /U/g,
                "T"
            );

    }


    // ========================================================
    // TRANSLATION
    // ========================================================

    const translation =
        translateSequence(
            sequence
        );


    // ========================================================
    // CODONS
    // ========================================================

    const codons = [];


    for (
        let i = 0;
        i + 2 < sequence.length;
        i += 3
    ) {

        codons.push(
            sequence.substring(
                i,
                i + 3
            )
        );

    }


    // ========================================================
    // ORFs
    // ========================================================

    const orfs =
        detectORFs(
            sequence
        );


    // ========================================================
    // CODON USAGE
    // ========================================================

    const codonUsage =
        calculateCodonUsage(
            sequence
        );


    // ========================================================
    // TM
    // ========================================================

    const tm =
        calculateTm(
            sequence
        );


    // ========================================================
    // SAVE GLOBAL DATA
    // ========================================================

    currentAnalysis = {

        header:
            parsed.header,

        sequence,

        type,

        length,

        A,
        T,
        U,
        G,
        C,

        gc,

        at,

        ambiguous,

        gcSkew:
            gcSkewValue,

        atSkew:
            atSkewValue,

        complement:
            comp,

        reverse:
            reversed,

        reverseComplement:
            revComp,

        dnaToRna:
            dnaRNA,

        rnaToDna:
            rnaDNA,

        codons,

        translation:
            translation.protein,

        startCodons:
            translation.startCount,

        stopCodons:
            translation.stopCount,

        orfs,

        codonUsage,

        tm

    };


    // ========================================================
    // UPDATE UI
    // ========================================================

    sequenceType.textContent =
        type;


    sequenceLength.textContent =
        length.toLocaleString();


    gcContent.textContent =
        gc.toFixed(2) +
        "%";


    atContent.textContent =
        at.toFixed(2) +
        "%";


    countA.textContent =
        A;

    countT.textContent =
        T;

    countU.textContent =
        U;

    countG.textContent =
        G;

    countC.textContent =
        C;


    gcCount.textContent =
        G + C;


    atCount.textContent =
        A + atBase;


    ambiguousCount.textContent =
        ambiguous;


    codonCount.textContent =
        codons.length;


    gcSkew.textContent =
        gcSkewValue.toFixed(4);


    atSkew.textContent =
        atSkewValue.toFixed(4);


    complement.textContent =
        displaySequence(
            comp
        );


    reverse.textContent =
        displaySequence(
            reversed
        );


    reverseComplement.textContent =
        displaySequence(
            revComp
        );


    dnaToRna.textContent =
        displaySequence(
            dnaRNA
        );


    rnaToDna.textContent =
        rnaDNA;


    translationResult.textContent =
        displaySequence(
            translation.protein
        );


    startCodonCount.textContent =
        translation.startCount;


    stopCodonCount.textContent =
        translation.stopCount;


    codonResult.textContent =
        codons.length
            ? codons.join(
                " - "
            )
            : "No complete codons.";


    tmResult.textContent =
        tm.toFixed(2) +
        " °C";


    // ========================================================
    // ORF UI
    // ========================================================

    if (
        !orfs.length
    ) {

        orfResults.textContent =
            "No complete ORFs detected.";

    }

    else {

        orfResults.innerHTML =
            orfs
                .slice(
                    0,
                    100
                )
                .map(
                    (
                        orf,
                        index
                    ) => {

                        return `
                        <div class="sequence-result">

                            <label>
                                ORF ${index + 1}
                            </label>

                            <div>

                                Frame: +${orf.frame}

                                <br>

                                Start: ${orf.start}

                                <br>

                                End: ${orf.end}

                                <br>

                                Length: ${orf.length} bp

                                <br>

                                Protein:
                                ${displaySequence(
                                    orf.protein,
                                    1000
                                )}

                            </div>

                        </div>
                        `;

                    }
                )
                .join("");

    }


    // ========================================================
    // CODON USAGE UI
    // ========================================================

    const codonRows =
        Object.entries(
            codonUsage
        )
        .filter(
            ([, count]) =>
                count > 0
        );


    if (
        !codonRows.length
    ) {

        codonUsageResult.textContent =
            "No complete standard codons found.";

    }

    else {

        codonUsageResult.innerHTML =
            codonRows
                .map(
                    (
                        [codon, count]
                    ) => {

                        return `
                        <div>
                            <strong>${codon}</strong>
                            → ${count}
                        </div>
                        `;

                    }
                )
                .join("");

    }


    // ========================================================
    // SHOW RESULTS
    // ========================================================

    results.classList.remove(
        "hidden"
    );


    // ========================================================
    // CHARTS
    // ========================================================

    createCharts(
        A,
        T,
        U,
        G,
        C,
        gc,
        at
    );

}


// ============================================================
// ANALYZE BUTTON
// ============================================================

analyzeBtn.addEventListener(
    "click",
    () => {

        loadingMessage.classList.remove(
            "hidden"
        );


        setTimeout(
            () => {

                try {

                    analyzeSequence();

                }

                catch (error) {

                    console.error(
                        error
                    );


                    errorMessage.textContent =
                        "An unexpected error occurred during analysis. Please check your sequence.";

                    results.classList.add(
                        "hidden"
                    );

                }

                finally {

                    loadingMessage.classList.add(
                        "hidden"
                    );

                }

            },
            30
        );

    }
);


// ============================================================
// FASTA FILE UPLOAD
// ============================================================

fastaFile.addEventListener(
    "change",
    function () {

        const file =
            this.files[0];


        if (!file) {

            return;

        }


        const reader =
            new FileReader();


        reader.onload =
            function (event) {

                sequenceInput.value =
                    event.target.result;

            };


        reader.onerror =
            function () {

                errorMessage.textContent =
                    "Unable to read the selected FASTA file.";

            };


        reader.readAsText(
            file
        );

    }
);


// ============================================================
// MOTIF SEARCH
// ============================================================

motifBtn.addEventListener(
    "click",
    function () {

        if (!currentAnalysis) {

            motifResult.textContent =
                "Please analyze a sequence first.";

            return;

        }


        const motif =
            motifInput.value
                .trim()
                .toUpperCase();


        if (!motif) {

            motifResult.textContent =
                "Please enter a motif.";

            return;

        }


        const allowedPattern =
            currentAnalysis.type === "RNA"
                ? /^[ACGURYSWKMBDHVN]+$/
                : /^[ACGTRYSWKMBDHVN]+$/;


        if (
            !allowedPattern.test(
                motif
            )
        ) {

            motifResult.textContent =
                `Invalid ${currentAnalysis.type} motif. Use valid nucleotide/IUPAC codes.`;

            return;

        }


        const positions =
            motifMatches(
                currentAnalysis.sequence,
                motif,
                currentAnalysis.type
            );


        if (
            !positions.length
        ) {

            motifResult.textContent =
                `No matches found for motif "${motif}".`;

            return;

        }


        motifResult.innerHTML = `

            <strong>
                ${positions.length}
                match(es) found
            </strong>

            <br><br>

            Positions:

            <br>

            ${positions
                .slice(
                    0,
                    1000
                )
                .join(", ")}

            ${
                positions.length > 1000
                    ? "<br>...more positions omitted..."
                    : ""
            }

        `;

    }
);


// ============================================================
// CREATE CHARTS
// ============================================================

function createCharts(
    A,
    T,
    U,
    G,
    C,
    gc,
    at
) {

    if (
        nucleotideChart
    ) {

        nucleotideChart.destroy();

    }


    if (
        contentChart
    ) {

        contentChart.destroy();

    }


    const nucleotideCanvas =
        document.getElementById(
            "nucleotideChart"
        );


    const contentCanvas =
        document.getElementById(
            "contentChart"
        );


    if (
        nucleotideCanvas &&
        typeof Chart !== "undefined"
    ) {

        nucleotideChart =
            new Chart(
                nucleotideCanvas,
                {

                    type: "bar",

                    data: {

                        labels: [
                            "A",
                            "T",
                            "U",
                            "G",
                            "C"
                        ],

                        datasets: [

                            {

                                label:
                                    "Nucleotide Count",

                                data: [
                                    A,
                                    T,
                                    U,
                                    G,
                                    C
                                ]

                            }

                        ]

                    },

                    options: {

                        responsive: true,

                        maintainAspectRatio:
                            false,

                        plugins: {

                            legend: {

                                display:
                                    false

                            }

                        },

                        scales: {

                            y: {

                                beginAtZero:
                                    true

                            }

                        }

                    }

                }
            );

    }


    if (
        contentCanvas &&
        typeof Chart !== "undefined"
    ) {

        contentChart =
            new Chart(
                contentCanvas,
                {

                    type:
                        "doughnut",

                    data: {

                        labels: [
                            "GC Content",
                            "AT Content"
                        ],

                        datasets: [

                            {

                                data: [
                                    gc,
                                    at
                                ]

                            }

                        ]

                    },

                    options: {

                        responsive: true,

                        maintainAspectRatio:
                            false,

                        plugins: {

                            legend: {

                                position:
                                    "bottom"

                            }

                        }

                    }

                }
            );

    }

}


// ============================================================
// PDF REPORT
// ============================================================

document
    .getElementById(
        "pdfBtn"
    )
    .addEventListener(
        "click",
        function () {

            if (
                !currentAnalysis
            ) {

                alert(
                    "Please analyze a sequence first."
                );

                return;

            }


            if (
                !window.jspdf ||
                !window.jspdf.jsPDF
            ) {

                alert(
                    "PDF library is not available."
                );

                return;

            }


            const {
                jsPDF
            } = window.jspdf;


            const pdf =
                new jsPDF();


            const data =
                currentAnalysis;


            let y = 20;


            const pageHeight =
                280;


            function addText(
                text,
                x = 20,
                fontSize = 10
            ) {

                pdf.setFontSize(
                    fontSize
                );


                const lines =
                    pdf.splitTextToSize(
                        String(text),
                        170
                    );


                if (
                    y +
                    lines.length * 6 >
                    pageHeight
                ) {

                    pdf.addPage();

                    y = 20;

                }


                pdf.text(
                    lines,
                    x,
                    y
                );


                y +=
                    lines.length * 6 +
                    4;

            }


            addText(
                `${data.type} / RNA Sequence Analysis Report`,
                20,
                18
            );


            addText(
                `Generated: ${new Date().toLocaleString()}`,
                20,
                9
            );


            addText(
                "BASIC INFORMATION",
                20,
                13
            );


            addText(
                `Sequence Type: ${data.type}`
            );


            addText(
                `Sequence Length: ${data.length}`
            );


            addText(
                `GC Content: ${data.gc.toFixed(2)}%`
            );


            addText(
                `AT Content: ${data.at.toFixed(2)}%`
            );


            addText(
                `Ambiguous Bases: ${data.ambiguous}`
            );


            addText(
                `GC Skew: ${data.gcSkew.toFixed(4)}`
            );


            addText(
                `AT Skew: ${data.atSkew.toFixed(4)}`
            );


            addText(
                `Melting Temperature: ${data.tm.toFixed(2)} °C`
            );


            addText(
                "NUCLEOTIDE COUNT",
                20,
                13
            );


            addText(
                `A: ${data.A}`
            );


            addText(
                `T: ${data.T}`
            );


            addText(
                `U: ${data.U}`
            );


            addText(
                `G: ${data.G}`
            );


            addText(
                `C: ${data.C}`
            );


            addText(
                "INPUT SEQUENCE",
                20,
                13
            );


            addText(
                data.sequence,
                20,
                8
            );


            addText(
                "COMPLEMENT",
                20,
                13
            );


            addText(
                data.complement,
                20,
                8
            );


            addText(
                "REVERSE",
                20,
                13
            );


            addText(
                data.reverse,
                20,
                8
            );


            addText(
                "REVERSE COMPLEMENT",
                20,
                13
            );


            addText(
                data.reverseComplement,
                20,
                8
            );


            addText(
                "DNA → RNA",
                20,
                13
            );


            addText(
                data.dnaToRna,
                20,
                8
            );


            addText(
                "RNA → DNA",
                20,
                13
            );


            addText(
                data.rnaToDna,
                20,
                8
            );


            addText(
                "TRANSLATION",
                20,
                13
            );


            addText(
                data.translation,
                20,
                8
            );


            addText(
                "ORF DETECTION",
                20,
                13
            );


            if (
                !data.orfs.length
            ) {

                addText(
                    "No complete ORFs detected."
                );

            }

            else {

                data.orfs
                    .slice(
                        0,
                        100
                    )
                    .forEach(
                        (
                            orf,
                            index
                        ) => {

                            addText(
                                `ORF ${index + 1}: Frame +${orf.frame}, Start ${orf.start}, End ${orf.end}, Length ${orf.length} bp`
                            );

                        }
                    );

            }


            pdf.save(
                `${data.type}-Sequence-Analysis-Report.pdf`
            );

        }
    );


// ============================================================
// REAL DOCX REPORT
// ============================================================

document
    .getElementById(
        "wordBtn"
    )
    .addEventListener(
        "click",
        async function () {

            if (
                !currentAnalysis
            ) {

                alert(
                    "Please analyze a sequence first."
                );

                return;

            }


            if (
                typeof docx ===
                "undefined"
            ) {

                alert(
                    "DOCX library is not available."
                );

                return;

            }


            const data =
                currentAnalysis;


            const {

                Document,

                Packer,

                Paragraph,

                TextRun,

                HeadingLevel,

                Table,

                TableRow,

                TableCell

            } = docx;


            const children = [];


            children.push(

                new Paragraph({

                    text:
                        `${data.type} Sequence Analysis Report`,

                    heading:
                        HeadingLevel.TITLE

                })

            );


            children.push(

                new Paragraph({

                    children: [

                        new TextRun(
                            `Generated: ${new Date().toLocaleString()}`
                        )

                    ]

                })

            );


            children.push(

                new Paragraph({

                    text:
                        "Basic Information",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            const basicRows = [

                [
                    "Sequence Type",
                    data.type
                ],

                [
                    "Sequence Length",
                    data.length
                ],

                [
                    "GC Content",
                    data.gc.toFixed(2) +
                    "%"
                ],

                [
                    "AT Content",
                    data.at.toFixed(2) +
                    "%"
                ],

                [
                    "Ambiguous Bases",
                    data.ambiguous
                ],

                [
                    "GC Skew",
                    data.gcSkew.toFixed(4)
                ],

                [
                    "AT Skew",
                    data.atSkew.toFixed(4)
                ],

                [
                    "Tm",
                    data.tm.toFixed(2) +
                    " °C"
                ]

            ];


            children.push(
                createDocxTable(
                    basicRows
                )
            );


            children.push(

                new Paragraph({

                    text:
                        "Nucleotide Count",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            children.push(

                createDocxTable([

                    [
                        "Nucleotide",
                        "Count"
                    ],

                    [
                        "A",
                        data.A
                    ],

                    [
                        "T",
                        data.T
                    ],

                    [
                        "U",
                        data.U
                    ],

                    [
                        "G",
                        data.G
                    ],

                    [
                        "C",
                        data.C
                    ]

                ])

            );


            children.push(

                new Paragraph({

                    text:
                        "Input Sequence",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            children.push(

                new Paragraph({

                    children: [

                        new TextRun(
                            data.sequence
                        )

                    ]

                })

            );


            children.push(

                new Paragraph({

                    text:
                        "Sequence Operations",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            children.push(

                createDocxTable([

                    [
                        "Operation",
                        "Result"
                    ],

                    [
                        "Complement",
                        data.complement
                    ],

                    [
                        "Reverse",
                        data.reverse
                    ],

                    [
                        "Reverse Complement",
                        data.reverseComplement
                    ],

                    [
                        "DNA → RNA",
                        data.dnaToRna
                    ],

                    [
                        "RNA → DNA",
                        data.rnaToDna
                    ]

                ])

            );


            children.push(

                new Paragraph({

                    text:
                        "Translation",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            children.push(

                new Paragraph({

                    children: [

                        new TextRun(
                            data.translation
                        )

                    ]

                })

            );


            children.push(

                new Paragraph({

                    text:
                        "ORF Detection",

                    heading:
                        HeadingLevel.HEADING_1

                })

            );


            if (
                !data.orfs.length
            ) {

                children.push(

                    new Paragraph({

                        text:
                            "No complete ORFs detected."

                    })

                );

            }

            else {

                data.orfs
                    .slice(
                        0,
                        100
                    )
                    .forEach(
                        (
                            orf,
                            index
                        ) => {

                            children.push(

                                new Paragraph({

                                    text:
                                        `ORF ${index + 1}: Frame +${orf.frame}, Start ${orf.start}, End ${orf.end}, Length ${orf.length} bp`

                                })

                            );

                        }
                    );

            }


            const document =
                new Document({

                    sections: [

                        {

                            children

                        }

                    ]

                });


            const blob =
                await Packer.toBlob(
                    document
                );


            const url =
                URL.createObjectURL(
                    blob
                );


            const link =
                document.createElement(
                    "a"
                );


            link.href =
                url;


            link.download =
                `${data.type}-Sequence-Analysis-Report.docx`;


            link.click();


            URL.revokeObjectURL(
                url
            );

        }
    );


// ============================================================
// DOCX TABLE HELPER
// ============================================================

function createDocxTable(
    rows
) {

    const {

        Table,

        TableRow,

        TableCell,

        Paragraph

    } = docx;


    return new Table({

        rows:
            rows.map(
                row => {

                    return new TableRow({

                        children:
                            row.map(
                                cell => {

                                    return new TableCell({

                                        children: [

                                            new Paragraph(
                                                String(cell)
                                            )

                                        ]

                                    });

                                }
                            )

                    });

                }
            )

    });

}


// ============================================================
// EXCEL REPORT
// ============================================================

document
    .getElementById(
        "excelBtn"
    )
    .addEventListener(
        "click",
        function () {

            if (
                !currentAnalysis
            ) {

                alert(
                    "Please analyze a sequence first."
                );

                return;

            }


            const data =
                currentAnalysis;


            const workbook =
                XLSX.utils.book_new();


            // ==================================================
            // SUMMARY
            // ==================================================

            const summary = [

                [
                    `${data.type} Sequence Analysis Report`,
                    ""
                ],

                [
                    "Sequence Type",
                    data.type
                ],

                [
                    "Sequence Length",
                    data.length
                ],

                [
                    "GC Content",
                    data.gc.toFixed(2) +
                    "%"
                ],

                [
                    "AT Content",
                    data.at.toFixed(2) +
                    "%"
                ],

                [
                    "Ambiguous Bases",
                    data.ambiguous
                ],

                [
                    "GC Skew",
                    data.gcSkew.toFixed(4)
                ],

                [
                    "AT Skew",
                    data.atSkew.toFixed(4)
                ],

                [
                    "Tm",
                    data.tm.toFixed(2) +
                    " °C"
                ]

            ];


            const summarySheet =
                XLSX.utils.aoa_to_sheet(
                    summary
                );


            XLSX.utils.book_append_sheet(
                workbook,
                summarySheet,
                "Summary"
            );


            // ==================================================
            // NUCLEOTIDES
            // ==================================================

            const nucleotideSheet =
                XLSX.utils.aoa_to_sheet([

                    [
                        "Nucleotide",
                        "Count"
                    ],

                    [
                        "A",
                        data.A
                    ],

                    [
                        "T",
                        data.T
                    ],

                    [
                        "U",
                        data.U
                    ],

                    [
                        "G",
                        data.G
                    ],

                    [
                        "C",
                        data.C
                    ]

                ]);


            XLSX.utils.book_append_sheet(
                workbook,
                nucleotideSheet,
                "Nucleotides"
            );


            // ==================================================
            // CODON USAGE
            // ==================================================

            const codonRows = [

                [
                    "Codon",
                    "Count"
                ]

            ];


            Object.entries(
                data.codonUsage
            ).forEach(
                (
                    [codon, count]
                ) => {

                    codonRows.push([
                        codon,
                        count
                    ]);

                }
            );


            const codonSheet =
                XLSX.utils.aoa_to_sheet(
                    codonRows
                );


            XLSX.utils.book_append_sheet(
                workbook,
                codonSheet,
                "Codon Usage"
            );


            // ==================================================
            // ORFs
            // ==================================================

            const orfRows = [

                [
                    "ORF",
                    "Frame",
                    "Start",
                    "End",
                    "Length"
                ]

            ];


            data.orfs.forEach(
                (
                    orf,
                    index
                ) => {

                    orfRows.push([

                        index + 1,

                        `+${orf.frame}`,

                        orf.start,

                        orf.end,

                        orf.length

                    ]);

                }
            );


            const orfSheet =
                XLSX.utils.aoa_to_sheet(
                    orfRows
                );


            XLSX.utils.book_append_sheet(
                workbook,
                orfSheet,
                "ORFs"
            );


            // ==================================================
            // OPERATIONS
            // ==================================================

            const operationSheet =
                XLSX.utils.aoa_to_sheet([

                    [
                        "Operation",
                        "Result"
                    ],

                    [
                        "Complement",
                        data.complement
                    ],

                    [
                        "Reverse",
                        data.reverse
                    ],

                    [
                        "Reverse Complement",
                        data.reverseComplement
                    ],

                    [
                        "DNA → RNA",
                        data.dnaToRna
                    ],

                    [
                        "RNA → DNA",
                        data.rnaToDna
                    ]

                ]);


            XLSX.utils.book_append_sheet(
                workbook,
                operationSheet,
                "Operations"
            );


            // ==================================================
            // DOWNLOAD
            // ==================================================

            XLSX.writeFile(
                workbook,
                `${data.type}-Sequence-Analysis-Report.xlsx`
            );

        }
    );


// ============================================================
// CLEAR
// ============================================================

clearBtn.addEventListener(
    "click",
    function () {

        sequenceInput.value =
            "";

        fastaFile.value =
            "";

        motifInput.value =
            "";

        results.classList.add(
            "hidden"
        );

        errorMessage.textContent =
            "";

        motifResult.textContent =
            "-";


        currentAnalysis =
            null;


        if (
            nucleotideChart
        ) {

            nucleotideChart.destroy();

            nucleotideChart =
                null;

        }


        if (
            contentChart
        ) {

            contentChart.destroy();

            contentChart =
                null;

        }

    }
);