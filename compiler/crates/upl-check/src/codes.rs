//! Stable diagnostic codes of the checker (`compiler/spec/diagnostics.md`).

macro_rules! codes {
    ($($name:ident = $code:literal, $title:literal;)*) => {
        $(pub const $name: &str = $code;)*
        /// Every code of this crate with its one-line title.
        pub const ALL: &[(&str, &str)] = &[$(($code, $title)),*];
    };
}

codes! {
    // E0100-E0199: duplicates, cycles, emit and modify rules.
    DUPLICATE_NAME = "E0100", "name declared twice";
    RESERVED_NAME = "E0101", "`index` declared as a name";
    DUPLICATE_ARGUMENT = "E0102", "argument given twice";
    CYCLE = "E0103", "dependency cycle";
    OLIGO_NOT_EMITTED = "E0104", "oligo not named by `emit`";
    EMIT_NOT_OLIGO = "E0105", "emitted name is not an oligo";
    MODIFY_NOT_OLIGO = "E0106", "`modify` does not name an oligo";
    DUPLICATE_TARGET = "E0107", "target listed twice";
    DUPLICATE_ROW = "E0108", "table row declared twice";
    DUPLICATE_COLUMN = "E0109", "table column declared twice";
    DUPLICATE_KEY = "E0110", "map key given twice";
    DUPLICATE_BINDING = "E0111", "target binds two rows of one table";
    DUPLICATE_MODIFY = "E0112", "second `modify` of one oligo";
    DUPLICATE_EMIT = "E0113", "oligo emitted twice";
    DUPLICATE_SITE_PART = "E0114", "site part declared twice";
    DUPLICATE_TRANSCRIPT = "E0115", "transcript targeted twice";

    // E0200-E0299: types and units.
    TYPE_MISMATCH = "E0200", "value of the wrong type or form";
    MISSING_ARGUMENT = "E0201", "required argument missing";
    TOO_MANY_POSITIONAL = "E0202", "too many positional arguments";
    MISSING_UNIT = "E0203", "bare number where a quantity is expected";
    WRONG_DIMENSION = "E0204", "quantity of the wrong dimension";
    UNEXPECTED_UNIT = "E0205", "quantity where a bare number is expected";
    COMPARISON_TYPES = "E0206", "comparison of two different types";
    OUT_OF_BOUNDS = "E0207", "literal outside the stated bounds";
    REVERSED_RANGE = "E0208", "range with start above end";
    ROW_CELL_COUNT = "E0209", "table row with the wrong number of cells";
    CELL_TYPE = "E0210", "table cell of the wrong type";
    CELL_LIST_LENGTH = "E0211", "list cell with the wrong number of elements";
    SEQUENCE_ALPHABET = "E0212", "letter outside the sequence alphabet";
    NOT_A_SEQUENCE = "E0213", "`part` or `oligo` is not a sequence";
    NOT_BOOL = "E0214", "condition that is not a bool";
    OPERAND_TYPE = "E0215", "operand of the wrong type for `+` or `-`";
    BAD_NUMBER = "E0216", "number that cannot be used";
    BAD_BASES = "E0217", "invalid `bases` string";
    BAD_REGION = "E0218", "malformed region";
    IMPOSSIBLE_REQUIREMENT = "E0219", "requirement that no value of the measurement can satisfy";

    // E0300-E0399: name resolution.
    UNKNOWN_NAME = "E0300", "unknown name";
    UNKNOWN_FUNCTION = "E0301", "unknown function";
    UNKNOWN_ARGUMENT = "E0302", "unknown argument name";
    UNKNOWN_WORD = "E0303", "unknown enumeration word";
    UNKNOWN_TARGET = "E0304", "unknown target";
    UNKNOWN_TABLE = "E0305", "unknown table";
    UNKNOWN_ROW = "E0306", "unknown table row";
    UNKNOWN_COLUMN = "E0307", "unknown table column";
    UNKNOWN_SITE_PART = "E0308", "unknown site part";
    MEASUREMENT_OUTSIDE_MEASURE = "E0309", "measurement function called outside `measure`";
    WRONG_CALL_KIND = "E0310", "function not allowed in this position";
    WRONG_NAME_KIND = "E0311", "name of the wrong kind";
    NO_SUCH_FIELD = "E0312", "`.name` on a value without fields";

    // E0400-E0499: sequences and lengths.
    PART_LENGTHS = "E0400", "part lengths cannot sum to the window length";
    MISSING_LENGTH = "E0401", "window length neither given nor fixed by the parts";
    SLICE_BOUNDS = "E0402", "slice outside the sequence";
    BAD_SLICE = "E0403", "invalid slice positions";
    LIST_INDEX = "E0404", "list index outside the list or not constant";
    INDEX_NEEDS_CYCLE = "E0405", "list element chosen by `index` without `cycle`";
    BAD_BINDING = "E0406", "invalid `binding` entries";
    TABLE_NOT_BOUND = "E0407", "table read but not bound by every target";
    MODIFICATION_SITE = "E0408", "two modifications at one site";
    MODIFICATION_POSITION = "E0409", "modification position outside the oligo";
    BAD_ALLOW_PAIR = "E0410", "`allow` pair names a sequence without a known span";
    COLUMN_IN_WINDOWS = "E0411", "table column used as an argument of `windows`";
    COLUMN_NOT_ALLOWED = "E0412", "number column used where a constant or a measurement is needed";

    // E0500-E0599: consistency.
    TARGET_SOURCE = "E0500", "target kind does not fit the source";
    CONDITIONS_FIELD = "E0501", "conditions lack a field the method reads";
    MISMATCHES_METHOD = "E0502", "`mismatches` without `end_to_end` or the reverse";
    BINDING_NEEDS = "E0503", "`binding` without `end_to_end` or `site`";
    MAX_GAP_NEEDS_BINDING = "E0504", "`max_gap` without `binding`";
    MASK_NEEDS_DROP = "E0505", "`mask` without `masked: drop`";
    INDEX_DEPENDENT = "E0506", "index-dependent name read before selection";
    STEP_MEASUREMENT = "E0507", "measurement of the wrong kind for this parameter";
    STEP_SOURCE = "E0508", "select step needs another source";
    ISOFORM_NOT_LAST = "E0509", "`isoform_coverage` is not the last step";
    BAD_PATTERN = "E0510", "invalid base pattern";
    PATTERN_REPEAT = "E0511", "pattern repeat bounds reversed";
    STEP_ARGUMENTS = "E0512", "select step without the arguments it needs";
    SAMPLE_IDS = "E0513", "sample ids do not fit the level";
    BAD_SPREAD = "E0514", "`spread` of fewer than two measurements or of different types";
    POSITION_OF = "E0515", "`start`/`end` of something that is not the site or a site part";
    INDEX_MISUSE = "E0516", "`index` used outside `part` and `oligo`";
    REFERENCE_NEEDED = "E0517", "no `reference` although the protocol reads the reference";
    SAMPLE_FILE_MISSING = "E0518", "sample file not found";
    SAMPLE_FILE_FORMAT = "E0519", "sample file without the named columns or with a non-numeric value column";
    RELAX_EMPTY = "E0520", "`relax` without levels, with an empty level or with too many";
    RELAX_THRESHOLD = "E0521", "threshold of `relax` is not a count";
    RELAX_NOT_SIMPLE = "E0522", "requirement of a level is not a simple bound on a measurement";
    RELAX_NO_BASE = "E0523", "level names nothing, or more than one thing, to relax";
    RELAX_TIGHTENS = "E0524", "level tightens instead of loosening";
    RELAX_UNPROVEN = "E0525", "loosening cannot be proven";
    RELAX_STEP = "E0526", "select step that a level cannot relax";
    RELAX_SELECT = "E0527", "`relax` with a select step that cannot keep earlier units";
    SEARCH_METHOD = "E0528", "`search: budgeted` on an end-to-end search";
    EXPERIMENT_ITEM = "E0530", "`experiment` line repeated, or `wash` without `hybridize`";
    TARGET_TYPE_UNKNOWN = "E0531", "thermodynamic measurement without a target type";
    TARGET_TYPE_NOT_APPLICABLE = "E0532", "`target:` on a measurement of DNA strands only";
    OFFTARGET_GENOME_EXPRESSION = "E0533", "`expression:` on an off-target measurement with `scope: genome`";
    OFFTARGET_POOL_NO_SAMPLE = "E0534", "`offtarget_pool(min_value:)` on a measurement without `expression:`";
    ONE_MISMATCH_SEED_SHORT = "E0535", "`seed: one_mismatch` with a `seed_floor` below 12 nt";
    SALT_MODEL = "E0536", "unknown experiment salt model";
    TRANSCRIPTS_NO_GENE = "E0537", "`transcripts:` chooses in a protocol without a `gene` target";
    ISOFORM_OLIGO = "E0538", "`isoform_coverage` cannot evaluate an emitted oligo (transcript targets)";
    BAD_TRANSCRIPT_ID = "E0539", "transcript target without a usable id";
    CDNA_SOURCE = "E0540", "`cdna` target with a source that is not spliced RNA";
    HYBRIDIZE_SUBJECTS = "E0541", "`hybridize` names an oligo twice, or `probes` next to a name";
    // E0545-E0547: positions relative to exon-exon junctions (`upl.md` 9.2).
    JUNCTION_OF = "E0545", "junction measurement of something that is not the site or a site part";
    JUNCTION_NO_EXONS = "E0546", "junction measurement on a target or source without exon structure";
    JUNCTION_MERGED_MODEL = "E0547", "junction measurement with gene targets tiled over all transcripts";
    // E0550-E0559: measurements against named subjects (`upl.md` 9.1).
    SUBJECT_SENSE = "E0550", "sense sequence measured against a subject of the same sense";
    SUBJECT_NOT_CONSTANT = "E0551", "subject sequence that is not a constant of the target";
    SUBJECT_EMPTY = "E0552", "subject that no target of the protocol has";
    SUBJECT_ID = "E0553", "transcript subject without a usable id";
    // E0554-E0560: modifications (`upl.md` 7.1, check 16).
    MODIFICATION_REGION = "E0554", "`of:` of a modification names no region of the oligo";
    MODIFICATION_BOUNDARY = "E0555", "`boundary` of two regions that are not adjacent in the oligo";
    MODIFICATION_NO_SITE = "E0556", "position rule of a modification that names no site";
    MODIFICATION_UNDECIDED = "E0557", "two modifications whose sites cannot be told apart statically";
    TEXT_COLUMN = "E0558", "`text` column read where no modification name is expected";
    MODIFICATION_PLACE = "E0559", "modification kind or position rule where it cannot stand";
    MODIFICATION_NAME = "E0560", "modification name that is empty or not usable text";
    // E0562-E0569: design-level oligos (`upl.md` 21). `E0568` is reported by `run`.
    DESIGN_READS_WINDOW = "E0562", "design-level oligo reads `site` or a measurement of a candidate";
    DESIGN_READS_INDEX = "E0563", "design-level oligo reads `index`";
    DESIGN_LEVEL_READ = "E0564", "design-level oligo reads a table column or an oligo its level does not have";
    DESIGN_EMITTED = "E0565", "design-level oligo named by `emit`";
    DESIGN_MEASURE_FUNCTION = "E0566", "measurement function not available for a design-level oligo";
    DESIGN_REQUIRE_MIXED = "E0567", "`require` that mixes design-level and candidate measurements, or two levels";
    DESIGN_REQUIREMENT_FAILED = "E0568", "design-level requirement not met";
    DESIGN_IN_SELECTION = "E0569", "design-level oligo or measurement used where candidates are processed";
    // E0570, E0571: `accept reference_hits` (`upl.md` 21.8). `W0611` is reported by `run`
    // (`encoding::codes::ACCEPTED_NO_HIT`).
    ACCEPT_REASON = "E0570", "`accept reference_hits` without a reason";
    ACCEPT_NOT_CHECKED = "E0571", "`accept reference_hits` on a declaration the reference check does not read";
    // E0572-E0579, W0034: the element level, `cross_dg` / `cross_bound` and `distinct`
    // (`upl.md` 21.9). `E0579` is reported by `run`.
    ELEMENT_COLUMN = "E0572", "`per element of` does not name a `seq` column of a table";
    ELEMENT_READ = "E0573", "oligo built per element, or its column, read where no element is chosen";
    CROSS_NOT_DESIGN = "E0574", "`cross_dg` or `cross_bound` outside a design-level measurement";
    DISTINCT_ARGUMENT = "E0575", "`distinct` without a list of sequences or without `index`";
    DISTINCT_UNBOUNDED = "E0576", "`distinct` for a target whose number of units has no static bound";
    DISTINCT_TOO_FEW = "E0577", "`distinct` over a list shorter than the units that may draw from it";
    DISTINCT_DUPLICATE = "E0578", "`distinct` over a list that holds a sequence twice";
    DISTINCT_EXHAUSTED = "E0579", "at run: `distinct` past the end of its list";
    // E0580-E0586, W0035, W0036: multi-strand complexes (`upl.md` 23).
    COMPLEX_STRANDS = "E0580", "`complex` with a strand list that cannot be used";
    COMPLEX_PAIR_OPERAND = "E0581", "`pair` operand that is not a part of exactly one listed strand";
    COMPLEX_NOT_COMPLEMENTARY = "E0582", "`pair` of two parts that are not reverse complements by construction";
    COMPLEX_HELIX = "E0583", "helix within one strand, or a part in two helices";
    COMPLEX_DISCONNECTED = "E0584", "declared helices do not connect the strands of the complex";
    COMPLEX_JUNCTION = "E0585", "`complex` without a junction energy or without its source";
    COMPLEX_WITHOUT = "E0586", "`without:` does not name a strand of the complex";
    // E0587-E0591, W0038, W0039: copies of a strand, a concentration per strand and later
    // steps (`upl.md` 23.5).
    COMPLEX_COPIES = "E0587", "`NAME * n` in the strands of a `complex` that cannot be used";
    COMPLEX_SITES = "E0588", "the paired part does not occur once per copy on the partner strand";
    COMPLEX_NOT_SITES = "E0589", "copies, a concentration per strand or later steps on a complex that is not one helix between two oligos";
    CONDITIONS_STRANDS = "E0590", "`strands:` of `conditions` names something that is no oligo";
    COMPLEX_THEN = "E0591", "`then:` or `dilution:` that cannot be used";

    // E0870-E0889: conditionals and compile-time repetition (`upl.md` section 19).
    IF_BRANCHES = "E0870", "branches of a conditional are not two sequences or two ints";
    IF_CONDITION = "E0871", "condition of `if` is not a comparison of ints or of a measurement";
    IF_INDEX_MEASUREMENT = "E0872", "condition of `if` reads an index-dependent measurement";
    NOT_COMPILE_TIME = "E0873", "repetition count, modulus or loop bound is not a constant int";
    EXPANSION_LIMIT = "E0874", "repetition or template call expands to too many copies";
    LOOP_VARIABLE = "E0875", "loop variable hides another name";
    CONDITIONAL_PLACE = "E0876", "per-candidate conditional outside a sequence expression";
    // E0877-E0884: templates (`upl.md` section 20).
    TEMPLATE_NAME = "E0877", "template with the name of a built-in function";
    TEMPLATE_PARAMETER = "E0878", "invalid template parameter";
    TEMPLATE_CLOSED = "E0879", "template body reads a name that is not a parameter";
    TEMPLATE_UNUSED_PARAMETER = "E0880", "template parameter that the body does not read";
    TEMPLATE_RECURSION = "E0881", "template calls itself";
    TEMPLATE_DEPTH = "E0882", "template calls nested too deep";
    TEMPLATE_RESULT = "E0883", "template body is not a sequence or an int";
    TEMPLATE_NOT_CALLED = "E0884", "template named without a call";
    // E0890-E0899: measure expressions (`upl.md` section 22).
    ARITH_OPERAND = "E0890", "operand of a measure expression is not a numeric measurement or a number";
    ARITH_UNITS = "E0891", "units of an arithmetic operation do not combine";
    ARITH_DIVISION_BY_ZERO = "E0892", "division by a constant zero";
    ARITH_CONSTANT = "E0893", "measure expression that reads no measurement";
    ARITH_PLACE = "E0894", "arithmetic outside a `measure` expression";
    LOOKUP_KEYS = "E0895", "invalid key of a `lookup` table";
    // E0896-E0899: table columns, `min`, `max` and `abs` in a measure expression
    // (`upl.md` 22.6).
    ARITH_LIST = "E0896", "list column outside a reduction, or a reduction of something that is no list";
    ARITH_LISTS_DIFFER = "E0897", "list columns of one reduction that do not have one length per row";
    ARITH_FUNCTION = "E0898", "`min`, `max` or `abs` with arguments it does not take";
    OPEN_LIST = "E0899", "list column of any length where its elements cannot be read";

    // E0700-E0719: extern declarations and external calls (E0720-E0739: binding, below).
    DUPLICATE_PLUGIN = "E0700", "plugin declared twice";
    DUPLICATE_SIGNATURE = "E0701", "function declared twice in one plugin";
    DUPLICATE_PARAMETER = "E0702", "parameter declared twice, or reserved";
    EXTERN_PARAM_TYPE = "E0703", "parameter type not allowed in this signature";
    EXTERN_DEFAULT = "E0704", "invalid default in an extern signature";
    EXTERN_FLAG = "E0705", "flag repeated or not allowed for this kind of function";
    UNKNOWN_PLUGIN = "E0710", "unknown plugin namespace";
    UNKNOWN_PLUGIN_FUNCTION = "E0711", "unknown function of a plugin";
    EXTERN_WRONG_KIND = "E0712", "external step used as a measurement, or the reverse";
    EXTERN_NEEDS_REFERENCE = "E0713", "external function with the flag `reference` in a protocol without a reference";

    // W0001-W0999: warnings.
    UNUSED_MEASURE = "W0001", "measurement that nothing reads";
    UNUSED_PART = "W0002", "part that nothing reads";
    UNUSED_TABLE = "W0003", "table that nothing reads";
    UNUSED_SAMPLE = "W0004", "sample that no measurement names";
    DESCENDING_LOWER_BETTER = "W0005", "lower-is-better measurement sorted descending";
    POOL_LIMIT_NO_EFFECT = "W0006", "`pool_limit` on a measurement already required to be at most 1";
    LOCAL_TOO_SHORT = "W0007", "`method: local` on a sequence shorter than 22 nt";
    STRAND_ON_SENSE = "W0008", "`strand: both` or `antisense` on a sense sequence";
    IMPLAUSIBLE_UNIT = "W0009", "concentration with an implausible unit";
    UNUSED_PLUGIN = "W0010", "plugin declared but never called";
    MIXED_SPREAD = "W0011", "difference of attributes of different kinds (YAML protocols)";
    RELAX_NO_EFFECT = "W0012", "level of `relax` that changes nothing";
    SHARED_ROW = "W0013", "table row with an emitted sequence bound by several targets";
    UNUSED_ROW = "W0014", "table row that no target binds";
    VACUOUS_REQUIREMENT = "W0015", "requirement that every value of the measurement satisfies";
    INLINE_REFERENCE = "W0016", "inline reference: the protocol names its reference files";
    TARGET_TYPE_SOURCE = "W0017", "stated target type disagrees with the source";
    THERMO_ON_SENSE = "W0018", "thermodynamic measurement of a sequence of the target's own strand";
    BUDGETED_SEARCH = "W0019", "`search: budgeted` may miss sites";
    UNUSED_TEMPLATE = "W0020", "template that nothing calls";
    ISOFORM_OLIGO_NOTE = "W0021", "`isoform_coverage` cannot evaluate an emitted oligo";
    AMBIGUOUS_BASE = "W0022", "emitted or design-level oligo with an ambiguity code from a literal";
    HYBRIDIZED_STRAND = "W0023", "hybridised oligo of the same strand as its target";
    CDNA_SEARCH_STRAND = "W0024", "antisense sequence searched on the sense strand for a cDNA target";
    MODIFIED_AS_DNA = "W0026", "thermodynamic measurement that scores a modified nucleotide or a spacer as unmodified DNA";
    DESIGN_LEVEL_CONSTANT = "W0031", "design-level oligo declared per target or per row with the same sequence everywhere";
    DESIGN_NOT_AUDITED = "W0032", "design-level oligos are not part of `audit` or `conditions`";
    MODIFY_NOT_CARRIED = "W0033", "oligo without a `modify` that concatenates an oligo with one";
    CROSS_SINGLE_INSTANCE = "W0034", "`cross_dg` or `cross_bound` on a level with a single instance";
    COMPLEX_UNCALIBRATED = "W0035", "complex measurement: declared helices and a user-supplied junction energy, uncalibrated";
    UNUSED_COMPLEX = "W0036", "complex that no measurement reads";
    COMPLEX_NOT_SWEPT = "W0037", "complex measurements are not swept by `conditions`";
    COMPLEX_SITES_EQUILIBRIUM = "W0038", "complex measurement: equilibrium of independent sites; kinetics, modified nucleotides and bridging not modelled";
    CONDITIONS_STRANDS_IGNORED = "W0039", "`strands:` of the conditions is ignored by `conditions`";
    LNA_NOT_PLACED = "W0040", "the LNA positions of a measured sequence cannot be determined: scored as DNA";
    // W0045: `upl.md` 22.6. (W0041-W0044 are not assigned in this table.)
    REDUCTION_EMPTY = "W0045", "reduction without `otherwise:` over a list that is empty for a row";
}

/// Binding an `extern` block to an installed plugin (`uprobe-upl plugin check`, later `run`).
/// These need the plugin registry and are not reported by `check`.
pub mod binding {
    pub const NOT_REGISTERED: &str = "E0720";
    pub const MISSING_FUNCTION: &str = "E0721";
    pub const SIGNATURE_MISMATCH: &str = "E0722";
    pub const PLUGIN_FAILED: &str = "E0723";

    /// Every binding code with its one-line title.
    pub const ALL: &[(&str, &str)] = &[
        (NOT_REGISTERED, "plugin not registered on this machine"),
        (
            MISSING_FUNCTION,
            "function declared but not implemented by the installed plugin",
        ),
        (
            SIGNATURE_MISMATCH,
            "declared signature differs from the installed plugin",
        ),
        (
            PLUGIN_FAILED,
            "plugin did not start or did not answer the handshake",
        ),
    ];
}
