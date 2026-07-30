// ==========================================================
// CZI -> TIF Converter + Filename Renamer  (Stage 0 / pre-processing)  --  V0.2.0
// Author : Kolja Hildenbrand
// Date   : 2026-06-19
// Status : Current
//
// Purpose: Two jobs, picked at startup (OPERATION):
//   (1) convert      : a folder of confocal .czi -> multi-channel .tif so the
//                      Mock (Stage 1) and SubBg+Coloc (Stage 2) macros can read
//                      them. Handles multi-SERIES czi, drops Zeiss label/overview
//                      thumbnails, optionally collapses a z-STACK.
//   (2) rename_only  : rename EXISTING .tif files (NO conversion) — e.g. to fix a
//                      wrong marker order or add a missing experiment token.
//
//   In BOTH operations the OUTPUT NAME is built by the same RENAME_MODE:
//     keep    : original base name.
//     prepend : <prefix>_<original>  (the simple "vorne anhaengen").
//     rebuild : reassemble from tokens into the schema
//               experiment_timepoint_cellLine_condition_marker1_marker2_CS_#
//               every field OPTIONAL except marker1 & marker2. Each field's value
//               comes from an existing token, a fixed literal, or is omitted.
//
//   WHY rename at Stage 0: Stage 1/2 map filename ORDER -> physical channel
//   (marker1->C1, marker2->C2; C1 is physically the 568 channel). If the names
//   carry the markers in the wrong order, the wrong background is subtracted from
//   the wrong channel and Manders coefficients are mis-attributed. Fixing the
//   names HERE, once, is cleaner than patching Mock + Coloc.
//
//   The 'rebuild' SMART DEFAULTS already propose the fix: the token ending in
//   568 -> marker1, the token ending in 488 -> marker2. You just confirm.
//
//   Preview: a pure ImageJ macro Dialog is modal (no live-as-you-type callback),
//   so BOTH operations use a click-loop: set options -> see the full old->new list
//   -> [apply] / [adjust] -> repeat. (convert previews each .czi by its output name;
//   multi-series .czi append _p2, _p3 at write time.)
//
// Requires: Bio-Formats (ships with Fiji; conversion only).
//
// Filename schema Stage 1/2 parse (positions remappable there via askTokenMapping):
//   experiment_timepoint_cellLine_condition_marker1_marker2_CS_#   (C3 = DAPI ALWAYS)
//   NOTE: OMIT 'experiment' -> the output is the canonical Stage 1/2 schema
//     timepoint_cellLine_condition_marker1_marker2_CS_#  (TOK_TP=0, TOK_M1=3, TOK_M2=4 —
//     the Stage 1/2 defaults, no remap needed). KEEP 'experiment' -> everything shifts
//     +1: set TOK_TP=1, TOK_M1=4, TOK_M2=5. Keep the field set CONSISTENT across a batch
//     (all with experiment, or none) so token positions don't drift per file.
//
// Output (inside <input>/):
//   convert     -> tif_converted/  <name>.tif  + name_map.csv
//   rename_only -> renamed/        <new>.tif   + rename_map.csv   (copies; originals untouched)
//   convert_log_<RUN_ID>.txt / the rename log live in the output folder.
//
// Changes vs V0.1.0:
//   - NEW OPERATION switch: convert | rename_only (rename existing tifs, no convert).
//   - NEW RENAME_MODE: keep | prepend | rebuild (replaces the old keep/template;
//     'template' = prepend-fixed-tokens is subsumed by 'rebuild' with fixed values).
//   - NEW rebuild: per-field token remap into the 8-field schema (incl. cellLine),
//     every field optional except the two markers; smart defaults swap 568->m1 / 488->m2.
//   - NEW interactive preview loop for BOTH operations (convert writes exactly the
//     previewed names) + rename_map.csv provenance; rename output is COPIED
//     (non-destructive), originals are left in place.
// ==========================================================


// ============== 1. CONFIG =================================

var INPUT_DIR;
var OUTPUT_DIR;
var RUN_ID;
var MACRO_VERSION = "0.2.0";

// Operation: "convert" (czi->tif) | "rename_only" (rename existing tifs).
var OPERATION = "convert";

// z handling for z-STACK czi (convert only): "as_is" | "single_mid" | "max"
//  - as_is      : keep the plane(s). Use ONLY if data is already 2D.
//  - single_mid : keep the middle z-plane. RECOMMENDED for colocalisation — a max
//                 projection merges signal from different depths and INFLATES coloc.
//  - max        : maximum-intensity projection over z.
var Z_MODE = "as_is";

// Output-name strategy: "keep" | "prepend" | "rebuild".
var RENAME_MODE = "keep";

// prepend mode: the literal added in front (e.g. an experiment name).
var PREPEND_PREFIX = "Exp";

// rebuild mode: the 8 schema fields, in OUTPUT order. Every field optional
// except marker1 & marker2. Per field, FIELD_SRC[i] says where the value comes
// from: -1 = omit, -2 = fixed (use FIELD_FIXED[i]), >=0 = take token at that
// index from the file's underscore-split name. -99 = not yet set (use smart default).
// NOTE: omitting 'experiment' yields the canonical Stage 1/2 schema
//   timepoint_cellLine_condition_marker1_marker2_CS_#  (no token remap needed there).
var FIELD_NAMES = newArray("experiment", "timepoint", "cellLine", "condition", "marker1", "marker2", "CS", "index");
var FIELD_SRC   = newArray(8);
var FIELD_FIXED = newArray(8);

// Series smaller than this (px, width OR height) are treated as Zeiss
// label/overview thumbnails and skipped (convert only).
var MIN_DIM = 256;

// Scratch globals (filled per run).
var BUILD_NOTE   = "";        // set by buildNewName: "" if clean, else a warn/skip reason
var RENAME_NEW   = newArray();// parallel to the file list: new base name ("" = skip)
var RENAME_NOTE  = newArray();// parallel: warning/skip note per file


// ============== MAIN ======================================

chooseInputDir();
RUN_ID = makeRunId();
initRebuildState();
askOperationAndMode();

if (OPERATION == "rename_only") files = listTifFiles();
else                            files = listCziFiles();
if (files.length == 0) exit("No matching files for operation '" + OPERATION + "' in the folder.");

exampleBase = stripExt(files[0]);
buildOutputDir();
logHeader(files.length);

configureAndPreview(files, exampleBase);   // set names + preview/adjust (both operations)
if (OPERATION == "rename_only") applyRenames(files);
else                            runConvert(files);
saveLog();


// ============== 2. SETUP ==================================

function chooseInputDir() {
    INPUT_DIR = getDirectory("Choose folder with images (.czi to convert, or .tif to rename)");
    if (INPUT_DIR == "") exit("No folder selected.");
}

function makeRunId() {
    getDateAndTime(y, mo, dw, d, h, mn, s, ms);
    return "" + y + IJ.pad(mo+1, 2) + IJ.pad(d, 2) + "_" + IJ.pad(h, 2) + IJ.pad(mn, 2);
}

// Reset the rebuild mapping so the first dialog shows SMART defaults (-99), and
// clear the fixed-value boxes.
function initRebuildState() {
    for (i = 0; i < FIELD_SRC.length; i = i + 1) { FIELD_SRC[i] = -99; FIELD_FIXED[i] = ""; }
}

// One dialog: operation + z handling (convert only) + output-name strategy.
function askOperationAndMode() {
    Dialog.create("Stage 0 — operation & naming");
    Dialog.addRadioButtonGroup("Operation:",
        newArray("convert czi to tif", "rename tif files only"), 2, 1, "convert czi to tif");
    Dialog.addMessage("--- z handling (conversion only; ignored for rename) ---");
    Dialog.addRadioButtonGroup("z:",
        newArray("as_is (already 2D)", "single middle plane", "max projection"),
        3, 1, "as_is (already 2D)");
    Dialog.addMessage("--- output name ---");
    Dialog.addRadioButtonGroup("rename:",
        newArray("keep original", "prepend prefix", "rebuild from tokens"),
        3, 1, "keep original");
    Dialog.show();

    op = Dialog.getRadioButton();
    if (op == "rename tif files only") OPERATION = "rename_only";
    else                              OPERATION = "convert";

    zc = Dialog.getRadioButton();
    if (zc == "max projection")           Z_MODE = "max";
    else if (zc == "single middle plane") Z_MODE = "single_mid";
    else                                  Z_MODE = "as_is";

    rc = Dialog.getRadioButton();
    if (rc == "prepend prefix")          RENAME_MODE = "prepend";
    else if (rc == "rebuild from tokens") RENAME_MODE = "rebuild";
    else                                  RENAME_MODE = "keep";
}

// prepend mode: ask the prefix.
function askPrependConfig() {
    Dialog.create("Prepend prefix");
    Dialog.addMessage("New name = <prefix>_<original>. The prefix is added to the FRONT.");
    Dialog.addString("Prefix:", PREPEND_PREFIX, 30);
    Dialog.show();
    PREPEND_PREFIX = trim(Dialog.getString());
}

// rebuild mode: per-field source dialog. For each of the 8 schema fields, pick a
// source token / "fixed value" / "(omit)", plus a fixed-value box used only when
// 'fixed value' is chosen. Defaults: smart on first open (568->marker1,
// 488->marker2, CS auto, tp=tok0, cond=tok1, index=last), prior choice on re-open.
function askRebuildConfig(exampleBase) {
    tokens = split(exampleBase, "_");
    n = tokens.length;
    tokLabels = newArray(n);
    for (i = 0; i < n; i = i + 1) tokLabels[i] = "tok" + i + ": " + tokens[i];
    choices = Array.concat(newArray("(omit)", "fixed value"), tokLabels);

    Dialog.create("Rebuild filename from tokens");
    Dialog.addMessage("Example file:  " + exampleBase
        + "\nTarget:  experiment_timepoint_cellLine_condition_marker1_marker2_CS_#"
        + "\nEvery field optional EXCEPT marker1 & marker2."
        + "\nPick a source token, or 'fixed value' + type it in the box, or '(omit)'.");
    for (i = 0; i < FIELD_NAMES.length; i = i + 1) {
        dl = defaultLabel(i, tokens, tokLabels);
        Dialog.addChoice(FIELD_NAMES[i] + ":", choices, dl);
        Dialog.addToSameRow();
        Dialog.addString("fixed:", FIELD_FIXED[i], 14);
    }
    Dialog.show();

    for (i = 0; i < FIELD_NAMES.length; i = i + 1) {
        ch = Dialog.getChoice();
        fx = Dialog.getString();
        FIELD_SRC[i]   = choiceToSrc(ch);
        FIELD_FIXED[i] = fx;
    }
}

function buildOutputDir() {
    if (OPERATION == "rename_only") {
        OUTPUT_DIR = INPUT_DIR + "renamed" + File.separator;
        if (!File.exists(OUTPUT_DIR)) File.makeDirectory(OUTPUT_DIR);
        mapPath = OUTPUT_DIR + "rename_map.csv";
        if (!File.exists(mapPath))
            File.append("original,new,rename_mode,macro_version,run_id", mapPath);
    } else {
        OUTPUT_DIR = INPUT_DIR + "tif_converted" + File.separator;
        if (!File.exists(OUTPUT_DIR)) File.makeDirectory(OUTPUT_DIR);
        mapPath = OUTPUT_DIR + "name_map.csv";
        if (!File.exists(mapPath))
            File.append("original_czi,series_index,output_tif,z_mode,macro_version,run_id", mapPath);
    }
}

function listCziFiles() {
    all = getFileList(INPUT_DIR);
    out = newArray();
    for (i = 0; i < all.length; i = i + 1)
        if (endsWith(toLowerCase(all[i]), ".czi")) out = Array.concat(out, all[i]);
    out = Array.sort(out);
    return out;
}

function listTifFiles() {
    all = getFileList(INPUT_DIR);
    out = newArray();
    for (i = 0; i < all.length; i = i + 1) {
        ln = toLowerCase(all[i]);
        if (endsWith(ln, ".tif") || endsWith(ln, ".tiff")) out = Array.concat(out, all[i]);
    }
    out = Array.sort(out);
    return out;
}

function logHeader(nFiles) {
    print("=== Stage 0 V" + MACRO_VERSION + " | run " + RUN_ID + " ===");
    print("operation  : " + OPERATION);
    print("rename mode : " + RENAME_MODE);
    if (OPERATION == "convert") print("z mode     : " + Z_MODE);
    print("input      : " + INPUT_DIR);
    print("output     : " + OUTPUT_DIR);
    print("files      : " + nFiles);
    print("---");
}


// ============== 3. RENAME LOGIC ===========================
// Shared by both operations. buildNewName() turns one original base name into the
// new base name (no extension), per RENAME_MODE. configureAndPreview() runs the
// click-loop preview; applyRenames() (rename) / runConvert() (convert) then write.

// Shared driver for BOTH operations: (re)configure -> preview -> apply/adjust loop.
// Leaves the resolved names in RENAME_NEW/RENAME_NOTE; the caller then runs
// applyRenames (rename_only) or runConvert (convert).
function configureAndPreview(files, exampleBase) {
    applied = false;
    while (!applied) {
        if (RENAME_MODE == "prepend")      askPrependConfig();
        else if (RENAME_MODE == "rebuild") askRebuildConfig(exampleBase);
        computeRenames(files);
        action = showPreview(files);
        if (action == "apply")            applied = true;
        else if (RENAME_MODE == "keep")   applied = true;   // nothing to adjust in keep mode
    }
}

// Build the new base name for one original base (no extension). Returns "" if the
// file must be SKIPPED (a required marker token is missing). Sets BUILD_NOTE.
function buildNewName(origBase) {
    BUILD_NOTE = "";
    // IJM pitfall: `return userFn(...)` trips "Numeric return value expected" — so
    // every sanitize()/joinUnderscore() result goes through an intermediate var.
    if (RENAME_MODE == "keep")    { r = sanitize(origBase); return r; }
    if (RENAME_MODE == "prepend") { r = sanitize(PREPEND_PREFIX + "_" + origBase); return r; }

    // rebuild
    tokens = split(origBase, "_");
    vals = newArray(FIELD_NAMES.length);
    for (i = 0; i < FIELD_NAMES.length; i = i + 1) { v = resolveField(i, tokens); vals[i] = v; }

    // markers (index 4, 5) are mandatory
    if (vals[4] == "" || vals[5] == "") {
        if (BUILD_NOTE == "") BUILD_NOTE = "marker missing";
        return "";
    }
    // soft warning: Stage 1/2 filter files by 'mock'/'moi' in the condition (index 3)
    if (vals[3] != "" && indexOf(toLowerCase(vals[3]), "mock") < 0
                      && indexOf(toLowerCase(vals[3]), "moi")  < 0)
        BUILD_NOTE = appendNote(BUILD_NOTE, "condition has no mock/moi");

    parts = newArray();
    for (i = 0; i < vals.length; i = i + 1) if (vals[i] != "") parts = Array.concat(parts, vals[i]);
    joined = joinUnderscore(parts);
    r = sanitize(joined);
    return r;
}

// Resolve one rebuild field to its string value. Out-of-range token -> "" + note.
function resolveField(i, tokens) {
    code = FIELD_SRC[i];
    if (code == -1) return "";                 // omit
    if (code == -2) return trim(FIELD_FIXED[i]);// fixed literal
    if (code >= 0) {
        if (code < tokens.length) return tokens[code];
        BUILD_NOTE = appendNote(BUILD_NOTE, "token " + code + " (" + FIELD_NAMES[i] + ") missing");
        return "";
    }
    return "";
}

// Compute new names for ALL files into the globals RENAME_NEW / RENAME_NOTE,
// de-duplicating collisions with a numeric suffix so preview == apply.
function computeRenames(files) {
    used = newArray();
    RENAME_NEW  = newArray(files.length);
    RENAME_NOTE = newArray(files.length);
    for (i = 0; i < files.length; i = i + 1) {
        nb = buildNewName(stripExt(files[i]));
        note = BUILD_NOTE;
        if (nb != "") {
            uniq = nb; k = 2;
            while (inArray(uniq, used)) { uniq = nb + "_" + k; k = k + 1; }
            if (uniq != nb) note = appendNote(note, "suffix added to avoid collision");
            nb = uniq;
            used = Array.concat(used, nb);
        }
        RENAME_NEW[i]  = nb;
        RENAME_NOTE[i] = note;
    }
}

// Show the old->new preview (first 20) + counts, ask apply/adjust.
function showPreview(files) {
    nShow = files.length; if (nShow > 20) nShow = 20;
    nSkip = 0; nWarn = 0;
    for (i = 0; i < files.length; i = i + 1) {
        if (RENAME_NEW[i] == "") nSkip = nSkip + 1;
        else if (RENAME_NOTE[i] != "") nWarn = nWarn + 1;
    }
    msg = "";
    for (i = 0; i < nShow; i = i + 1) {
        if (RENAME_NEW[i] == "") line = files[i] + "   ->   (SKIP: " + RENAME_NOTE[i] + ")";
        else {
            line = files[i] + "   ->   " + RENAME_NEW[i] + ".tif";
            if (RENAME_NOTE[i] != "") line = line + "   [" + RENAME_NOTE[i] + "]";
        }
        msg = msg + line + "\n";
    }
    if (files.length > nShow) msg = msg + "... (+" + (files.length - nShow) + " more)\n";
    if (OPERATION == "convert")
        msg = msg + "(.czi shown by its converted name; extra series append _p2, _p3 ...)\n";

    Dialog.create("Preview");
    Dialog.addMessage(files.length + " files   |   " + nSkip + " skipped   |   " + nWarn + " warnings");
    Dialog.addMessage(msg);
    Dialog.addRadioButtonGroup("Action:", newArray("apply to all", "adjust"), 1, 2, "apply to all");
    Dialog.show();
    if (Dialog.getRadioButton() == "adjust") return "adjust";
    return "apply";
}

// Copy each file to OUTPUT_DIR under its new name (non-destructive) + log to map.
function applyRenames(files) {
    nDone = 0;
    for (i = 0; i < files.length; i = i + 1) {
        if (RENAME_NEW[i] == "") { print("  SKIP " + files[i] + " (" + RENAME_NOTE[i] + ")"); continue; }
        src = INPUT_DIR + files[i];
        dst = OUTPUT_DIR + RENAME_NEW[i] + ".tif";
        File.copy(src, dst);
        File.append(files[i] + "," + RENAME_NEW[i] + ".tif," + RENAME_MODE
                  + "," + MACRO_VERSION + "," + RUN_ID, OUTPUT_DIR + "rename_map.csv");
        print("  " + files[i] + "  ->  " + RENAME_NEW[i] + ".tif");
        nDone = nDone + 1;
    }
    print("=== renamed " + nDone + " of " + files.length + " file(s) -> " + OUTPUT_DIR + " ===");
}


// ----- rebuild dialog helpers -----

// Default choice label for field i: reflect a prior choice (adjust loop), else a
// SMART default (the built-in marker-order fix).
function defaultLabel(fieldIdx, tokens, tokLabels) {
    // Same `return userFn(...)` pitfall: srcToLabel()/labelAt() via an intermediate var.
    if (FIELD_SRC[fieldIdx] != -99) { lbl = srcToLabel(FIELD_SRC[fieldIdx], tokLabels); return lbl; }
    n = tokens.length;
    if (fieldIdx == 0) return "(omit)";                                       // experiment
    if (fieldIdx == 1) { lbl = labelAt(tokLabels, 0); return lbl; }           // timepoint -> tok0
    if (fieldIdx == 2) { lbl = labelAt(tokLabels, 1); return lbl; }           // cellLine  -> tok1
    if (fieldIdx == 3) { lbl = labelAt(tokLabels, 2); return lbl; }           // condition -> tok2
    if (fieldIdx == 4) { k = findSuffixToken(tokens, "568"); lbl = labelAt(tokLabels, k); return lbl; } // marker1 -> 568
    if (fieldIdx == 5) { k = findSuffixToken(tokens, "488"); lbl = labelAt(tokLabels, k); return lbl; } // marker2 -> 488
    if (fieldIdx == 6) { k = findPrefixToken(tokens, "CS");  lbl = labelAt(tokLabels, k); return lbl; } // CS
    if (fieldIdx == 7) { lbl = labelAt(tokLabels, n - 1); return lbl; }       // index -> last token
    return "(omit)";
}

// Parse a choice label back to a FIELD_SRC code.
function choiceToSrc(choiceLabel) {
    if (choiceLabel == "(omit)")      return -1;
    if (choiceLabel == "fixed value") return -2;
    c = indexOf(choiceLabel, ":");                 // "tokN: value"
    if (c < 0) return -1;
    r = parseInt(substring(choiceLabel, 3, c));    // digits after "tok"
    if (isNaN(r)) return -1;
    return r;
}

// FIELD_SRC code -> choice label (for re-opening the dialog pre-filled).
function srcToLabel(code, tokLabels) {
    if (code == -1) return "(omit)";
    if (code == -2) return "fixed value";
    if (code >= 0 && code < tokLabels.length) return tokLabels[code];
    return "(omit)";
}

function labelAt(tokLabels, i) {
    if (i >= 0 && i < tokLabels.length) return tokLabels[i];
    return "(omit)";
}

// Index of the first token whose value ends with `suffix` (case-insensitive), else -1.
function findSuffixToken(tokens, suffix) {
    for (i = 0; i < tokens.length; i = i + 1)
        if (endsWith(toLowerCase(tokens[i]), toLowerCase(suffix))) return i;
    return -1;
}

// Index of the first token whose value starts with `prefix` (case-insensitive), else -1.
function findPrefixToken(tokens, prefix) {
    for (i = 0; i < tokens.length; i = i + 1)
        if (startsWith(toLowerCase(tokens[i]), toLowerCase(prefix))) return i;
    return -1;
}

function appendNote(note, add) {
    if (note == "") return add;
    return note + "; " + add;
}

function joinUnderscore(parts) {
    s = "";
    for (i = 0; i < parts.length; i = i + 1) { if (i > 0) s = s + "_"; s = s + parts[i]; }
    return s;
}

function stripExt(fname) {
    if (lastIndexOf(fname, ".") > 0) return substring(fname, 0, lastIndexOf(fname, "."));
    return fname;
}


// ============== 4. CONVERT ================================
// Opens every series of one .czi via Bio-Formats, drops label/overview
// thumbnails, applies the z choice, saves each real series as a tif.

function runConvert(files) {
    setBatchMode(true);
    nOut = 0;
    for (f = 0; f < files.length; f = f + 1) {
        // use the name resolved + previewed by configureAndPreview (RENAME_NEW[f]).
        if (RENAME_NEW[f] == "") { print("  SKIP " + files[f] + " (" + RENAME_NOTE[f] + ")"); continue; }
        print("[" + (f+1) + "/" + files.length + "] " + files[f] + "  ->  " + RENAME_NEW[f] + ".tif");
        w = convertOne(files[f], RENAME_NEW[f]);   // intermediate var (avoid user-fn result inline)
        nOut = nOut + w;
        cleanup();
    }
    print("=== DONE: wrote " + nOut + " tif(s) -> " + OUTPUT_DIR + " ===");
}

// Returns how many tif files were written for this czi. outBase = the resolved
// output base name (from configureAndPreview); extra real series append _p2, _p3...
function convertOne(fname, outBase) {
    before = getList("image.titles");
    // Bio-Formats: open ALL series as separate images (multi-position czi -> many;
    // single-position -> one + maybe label/overview thumbnails).
    // NOTE: confirm this option string via Plugins>Macros>Record on your build.
    run("Bio-Formats Importer",
        "open=[" + INPUT_DIR + fname + "] color_mode=Default view=Hyperstack "
      + "stack_order=XYCZT open_all_series");
    opened = newImagesSince(before);
    if (opened.length == 0) { print("  WARN: nothing opened for " + fname); return 0; }

    written = 0;
    realIdx = 0;                                    // counts only the kept (real) series
    for (s = 0; s < opened.length; s = s + 1) {
        selectWindow(opened[s]);
        // Drop Zeiss label / overview thumbnails (much smaller than acquisition).
        if (getWidth() < MIN_DIM || getHeight() < MIN_DIM) {
            print("  skip series '" + opened[s] + "' (" + getWidth() + "x" + getHeight()
                + " < " + MIN_DIM + " px) — looks like a label/overview");
            close();
            continue;
        }
        realIdx = realIdx + 1;
        applyZ();                                   // collapse z if needed (active image)
        outName = outBase;
        if (realIdx > 1) outName = outBase + "_p" + realIdx;   // multi-series disambiguation
        saveAs("Tiff", OUTPUT_DIR + outName + ".tif");
        print("  -> " + outName + ".tif");
        File.append(fname + "," + realIdx + "," + outName + ".tif," + Z_MODE
                  + "," + MACRO_VERSION + "," + RUN_ID, OUTPUT_DIR + "name_map.csv");
        written = written + 1;
    }
    return written;
}

// Collapse the z dimension of the ACTIVE image per Z_MODE (no-op if single plane).
function applyZ() {
    Stack.getDimensions(w, h, c, z, t);
    if (z <= 1) return;                             // already 2D — nothing to do
    if (Z_MODE == "max") {
        run("Z Project...", "projection=[Max Intensity]");   // -> MAX_<title>, channels kept
    } else if (Z_MODE == "single_mid") {
        mid = round(z / 2); if (mid < 1) mid = 1;
        run("Duplicate...", "title=zpick duplicate slices=" + mid);   // all channels at z=mid
    } else {
        print("  WARN: z-stack with " + z + " planes kept AS-IS — Stage 1/2 expect ONE plane");
    }
}

// ============== 5. UTILS ==================================

// Replace characters that would break a filename or the underscore token scheme.
function sanitize(s) {
    s = replace(s, " ", "-");
    s = replace(s, "/", "-");
    return s;
}

// Titles of images opened since the `before` snapshot (Bio-Formats may open
// several series at once; the active window alone is not reliable).
function newImagesSince(before) {
    cur = getList("image.titles");
    out = newArray();
    for (i = 0; i < cur.length; i = i + 1)
        if (!inArray(cur[i], before)) out = Array.concat(out, cur[i]);
    return out;
}

function inArray(v, arr) {
    for (i = 0; i < arr.length; i = i + 1) if (arr[i] == v) return true;
    return false;
}

function cleanup() {
    while (nImages > 0) { selectImage(nImages); close(); }
}

function saveLog() {
    if (!isOpen("Log")) return;
    selectWindow("Log");
    logName = "convert_log_" + RUN_ID + ".txt";
    if (OPERATION == "rename_only") logName = "rename_log_" + RUN_ID + ".txt";
    saveAs("Text", OUTPUT_DIR + logName);
}
