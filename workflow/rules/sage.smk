



rule create_sage_config:
    input:
        mzml     = SpectraDir + '{spectrum_name}.mgf',   # prefer mzML for Sage
        # if you still have MGF, add: mgf = SpectraDir + '{spectrum_name}.mgf'
        fasta    = DatabaseDirectory+ReferenceDBName+'.fasta'                            # e.g., a global or per-sample mapping
    output:
        ExperimentDir + '{spectrum_name}/Sage/config_sage.json'
    params:
        # mirror your XTandem constants; reuse them to keep one source of truth
        prec_plus  = XTANDEM_PMMEP,     # parent monoisotopic mass error plus
        prec_minus = XTANDEM_PMMEM,     # parent monoisotopic mass error minus
        prec_units = XTANDEM_PMMEU,     # 'ppm' or 'Da'/'da'
        frag_tol   = XTANDEM_FMME,      # e.g., 0.02
        frag_units = XTANDEM_FMMEU,     # 'Da'/'da' or 'ppm'
        mods_fix   = XTANDEM_MODS_FIX,  # e.g., '57@C'
        mods_var   = XTANDEM_MODS_VAR,  # e.g., '15.99@M'
        mods_var_n = XTANDEM_MODS_VAR_NTERM,  # e.g., '42.0106@[' (optional)
        missed     = 2,                 # default; adjust if you expose this in your workflow
        enzyme     = "trypsin",         # XTandem default in your rule; see mapping below
        out_dir    = ExperimentDir + '{spectrum_name}/Sage'
    run:
        import json, os, re

        def _lower(x): return (x or "").strip().lower()
        def _is_ppm(u): return 'ppm' in _lower(u)
        def _as_float(x):
            try: return float(x)
            except: return None

        # ---------- tolerances ----------
        prec_key = 'ppm' if _is_ppm(params.prec_units) else 'da'
        prec_plus  = _as_float(params.prec_plus)  or 10.0
        prec_minus = _as_float(params.prec_minus) or 10.0
        precursor_tol = {prec_key: [-prec_minus, prec_plus]}

        frag_key = 'ppm' if _is_ppm(params.frag_units) else 'da'
        frag     = _as_float(params.frag_tol) or (20.0 if frag_key == 'ppm' else 0.02)
        fragment_tol = {frag_key: [-frag, +frag]}

        # ---------- modifications ----------
        def split_mods(s):
            out = []
            if not s: return out
            for tok in filter(None, [t.strip() for t in str(s).split(',')]):
                m = re.match(r'^([-+]?\d*\.?\d+)\s*@\s*(.+)$', tok)
                if m: out.append((round(float(m.group(1)), 6), m.group(2).strip()))
            return out

        static_mods = {}
        if params.mods_fix:
            for mass, target in split_mods(params.mods_fix):
                static_mods[target] = mass

        variable_mods_map = {}
        for src in [params.mods_var, params.mods_var_n]:
            if src:
                for mass, target in split_mods(src):
                    variable_mods_map.setdefault(target, []).append(mass)

        # ---------- enzyme mapping ----------
        # Your XTandem rule uses default trypsin (no explicit cleavage rule in XML).
        # Sage representation:
        #   trypsin -> cleave_at="KR", restrict="P", c_terminal=True
        enzyme_block = dict(
            missed_cleavages = int(params.missed),
            min_len = 5,
            max_len = 50,
            cleave_at = "KR" if params.enzyme.lower() == "trypsin" else "KR",
            restrict  = "P"  if params.enzyme.lower() == "trypsin" else "P",
            c_terminal = True
        )

        # ---------- base config ----------
        cfg = {
            "database": {
                "prefilter": True,
                "prefilter_chunk_size": 10000,
                "bucket_size": 32768,
                "enzyme": enzyme_block,
                "peptide_min_mass": 500.0,
                "peptide_max_mass": 5000.0,
                "ion_kinds": ["b", "y"],
                "min_ion_index": 2,
                "decoy_tag": "rev_",
                "generate_decoys": True,
                "fasta": input.fasta
            },
            "precursor_tol": precursor_tol,
            "fragment_tol":  fragment_tol,
            "min_peaks": 15,
            "max_peaks": 150,
            "min_matched_peaks": 6,
            "max_fragment_charge": 1,
            "report_psms": 1,
            "output_directory": params.out_dir,
            "mzml_paths": [input.mzml]
        }

        if static_mods:
            cfg["database"]["static_mods"] = static_mods
        if variable_mods_map:
            cfg["database"]["variable_mods"] = variable_mods_map

        # If you still use MGF at this stage, carry the path as a hint (non-Sage field)
        if "mgf" in input:
            cfg["source_file_hint"] = input.mgf

        os.makedirs(params.out_dir, exist_ok=True)
        with open(output[0], "w") as fh:
            json.dump(cfg, fh, indent=2)


rule run_sage:
    input:
        config_json = ExperimentDir + "{spectrum_name}/Sage/config_sage.json"
    output:
        tsv  = ExperimentDir + "{spectrum_name}/Sage/results.sage.tsv",
        meta = ExperimentDir + "{spectrum_name}/Sage/results.json"
    params:
        outdir = ExperimentDir + "{spectrum_name}/Sage"
    threads: 50
    log:
        ExperimentDir + "{spectrum_name}/Sage/sage.log"
    conda:
        "envs/sage.yml"
    shell:
        r"""
        mkdir -p {params.outdir}
        export RAYON_NUM_THREADS={threads}
        sage -o {params.outdir} {input.config_json} \
            > >(tee {log}) 2> >(tee -a {log} >&2)
        test -s {output.tsv} && test -s {output.meta}
        """


# Snakefile

rule slim_sage_results:
    """
    Truncate an overlong protein-group column in a SAGE results TSV to avoid
    'field larger than field limit (131072)' when parsing downstream.

    Usage example:
      snakemake -j1 results/SIHUMIX_s7_sage_uniref90/CAMPI_SIHUMIx/S07/Sage/results.sage.slim.tsv
    """
    input:
        ExperimentDir + "{spectrum_name}/Sage/results.sage.tsv"
    output:
        ExperimentDir + "{spectrum_name}/Sage/results.sage.slim.tsv"
    params:
        # Keep under Python's default csv.field_size_limit (131072).
        maxlen=120000,
        # Column name candidates (case-insensitive) for the large protein group column.
        col_candidates="protein_group|protein_groups|protein_ids|proteins",
        # Scan column aliases to read from (case-insensitive)
        scan_col_candidates="scannr|scan_nr|scan|scannumber|scanid",
        # Target spectrum id header (case-insensitive) to overwrite
        spectrum_id_header="spectrum_id"
    shell:
        r"""
        awk -v FS='\t' -v OFS='\t' \
            -v MAXLEN="{params.maxlen}" \
            -v CANDS="{params.col_candidates}" \
            -v SCAN_CANDS="{params.scan_col_candidates}" \
            -v SPEC_HDR="{params.spectrum_id_header}" '
        BEGIN{{
            CANDS="|" CANDS "|"
            SCAN_CANDS="|" SCAN_CANDS "|"
            target_col=0
            scan_col=0
            specid_col=0
        }}
        NR==1{{
            # Locate columns (case-insensitive)
            for(i=1;i<=NF;i++){{
                hdr=tolower($i)
                if(!target_col && index(CANDS, "|" hdr "|"))            target_col=i
                if(!scan_col   && index(SCAN_CANDS, "|" hdr "|"))       scan_col=i
                if(!specid_col && hdr==tolower(SPEC_HDR))               specid_col=i
            }}
            print
            next
        }}
        {{
            # Overwrite spectrum_id with scannr (if both columns exist)
            if(scan_col>0 && specid_col>0) {{
                $specid_col = $scan_col
            }}
            # Truncate overly long protein-group-like column
            if(target_col>0 && length($target_col)>MAXLEN){{
                $target_col = substr($target_col, 1, MAXLEN) "...[TRUNC]"
            }}
            print
        }}' "{input}" > "{output}"
        """







