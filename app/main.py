import streamlit as st
import pandas as pd
from pathlib import Path

from parser import load_gene_summary, load_countsummary, load_mle_gene_summary

from plots import (
    build_volcano_plot,
    build_read_distribution_plot,
    compute_gini_index,
    build_mapping_summary_plot,
    build_replicate_correlation_plot,
    figure_to_png_bytes,
    compare_gene_summaries,
    build_screen_comparison_plot,
    build_zerocounts_plot,
    build_correlation_heatmap,
    build_pca_plot,
    build_beta_comparison_plot,
    build_beta_score_plot,
)
from library_check import count_sample_columns, filter_observed, summarize_observed, write_observed_count_table

from convergence import (
    find_convergent_sgrnas,
    summarize_gene_convergence,
    parse_gene_names,
    split_control_genes,
    unmatched_control_names,
)
from consensus import build_consensus_table, describe_duplicate_genes, find_duplicate_genes, gene_overlap_report
from pipeline import (
    run_mageck_count,
    run_mageck_test,
    run_mageck_mle,
    validate_count_inputs,
    validate_run_prefix,
    run_folder_has_files,
)
st.set_page_config(page_title="MAGeCK Dashboard", layout="wide")
st.title("MAGeCK Dashboard")

DATA_INPUT_DIR = Path("data/input")


def list_available_files():
    """List all files under data/input, as paths relative to that folder.

    Excludes hidden files (starting with a dot), such as .gitkeep,
    which exist only to keep the folder tracked in git.
    """
    return sorted(
        str(p.relative_to(DATA_INPUT_DIR))
        for p in DATA_INPUT_DIR.rglob("*")
        if p.is_file() and not p.name.startswith(".")
    )

@st.cache_data(show_spinner=False)
def summarize_count_file(path_str: str, modified_time: float) -> dict:
    """Summarize never-observed sgRNAs in a count table file (cached per file version)."""
    counts_df = pd.read_csv(path_str, sep="\t")
    sample_columns = count_sample_columns(counts_df)
    if not sample_columns:
        return {"total": len(counts_df), "unobserved": 0, "unobserved_fraction": 0.0, "by_prefix": pd.DataFrame()}

    id_column = "sgRNA" if "sgRNA" in counts_df.columns else counts_df.columns[0]
    return summarize_observed(counts_df, sample_columns, id_column=id_column)

def observed_only_option(count_path, key: str) -> bool:
    """Warn about never-observed sgRNAs in a count table and offer to exclude them.

    Returns True if the user chose to use only observed sgRNAs.
    """
    if count_path is None or not Path(count_path).exists():
        return False

    summary = summarize_count_file(str(count_path), Path(count_path).stat().st_mtime)
    if summary["unobserved"] == 0:
        return False

    st.warning(
        f"{summary['unobserved']:,} of {summary['total']:,} sgRNAs ({summary['unobserved_fraction']:.1%}) "
        "have zero reads in every sample, which usually means part of the library file was not used "
        "in this screen. MAGeCK leaves them out of the median calculation, but they still count toward "
        "each sample's zero-count fraction. Above 30% zero-count sgRNAs MAGeCK warns that median "
        "normalization may be unstable, and above 45% it switches to total-count normalization."
    )
    with st.expander("Never-observed sgRNAs by ID prefix"):
        st.dataframe(summary["by_prefix"], use_container_width=True)
    return st.checkbox("Use only sgRNAs observed in at least one sample", value=True, key=key)

def apply_observed_filter(counts_df: pd.DataFrame, key: str) -> pd.DataFrame:
    """Warn about never-observed sgRNAs in a loaded count table and optionally drop them.

    Returns the filtered table if the user keeps the checkbox on, otherwise the original.
    """
    sample_columns = count_sample_columns(counts_df)
    if not sample_columns:
        return counts_df

    id_column = "sgRNA" if "sgRNA" in counts_df.columns else counts_df.columns[0]
    summary = summarize_observed(counts_df, sample_columns, id_column=id_column)
    if summary["unobserved"] == 0:
        return counts_df

    st.warning(
        f"{summary['unobserved']:,} of {summary['total']:,} sgRNAs ({summary['unobserved_fraction']:.1%}) "
        "have zero reads in every sample. Keeping them adds points at (0, 0) that inflate the "
        "correlation values (the PCA is not affected, since it standardizes each sgRNA)."
    )
    with st.expander("Never-observed sgRNAs by ID prefix"):
        st.dataframe(summary["by_prefix"], use_container_width=True)

    if st.checkbox("Exclude never-observed sgRNAs", value=True, key=key):
        filtered = filter_observed(counts_df, sample_columns)
        st.caption(f"Using {len(filtered):,} sgRNAs after excluding never-observed ones.")
        return filtered
    return counts_df

def require_count_table(df: pd.DataFrame, min_samples: int = 2) -> bool:
    """Return True if df looks like a per-sample count table; otherwise show an error."""
    if len(count_sample_columns(df)) >= min_samples:
        return True
    st.error(
        "This file doesn't look like a MAGeCK per-sample count table. Expected the sgRNA and Gene columns "
        f"followed by at least {min_samples} numeric sample columns (e.g. count.txt). Gene or sgRNA summary "
        "files and the countsummary are not valid here."
    )
    return False


def load_or_report(loader, source, description: str, empty=None):
    """Call a result-file loader; on a bad file show an error and return `empty`.

    Only input and file errors are handled (ValueError, which includes the pandas
    parse errors, and OSError); any other exception is a bug and still propagates.
    """
    try:
        return loader(source)
    except (ValueError, OSError) as error:
        st.error(f"Could not read {description}: {error}")
        return empty

def prefix_is_ready(prefix: str, key: str) -> bool:
    """Validate an output prefix and require confirmation before reusing a run folder.

    Shows an error for each problem with the prefix. If its run folder already has
    files, shows a warning and an "Overwrite existing results" checkbox. Returns True
    only when the prefix is valid and (the folder is new or the box is ticked). The
    checkbox key includes the prefix, so a tick never carries over to another folder.
    """
    problems = validate_run_prefix(prefix)
    for problem in problems:
        st.error(problem)
    if problems:
        return False

    if run_folder_has_files(Path("data/pipeline_runs"), prefix):
        st.warning(
            f"The run folder data/pipeline_runs/{prefix} already contains files. Running again overwrites "
            "files with the same names; other old files stay. Tick the box to continue, or change the prefix."
        )
        return st.checkbox("Overwrite existing results", key=f"{key}::{prefix}")
    return True


section = st.sidebar.radio(
    "Section",
    ["Pipeline", "Quality Control", "Results", "Comparisons"],
)

if section == "Pipeline":
    st.header("Pipeline")
    sub_count, sub_test, sub_mle = st.tabs(["Run Count", "Run Test", "Run MLE"])

    with sub_count:
        st.write(
            "`mageck count` aligns raw FASTQ reads to your sgRNA library and builds a table of read "
            "counts per sgRNA per sample, along with per-sample QC metrics (mapping rate, Gini index, "
            "zero-count sgRNAs). This is the first step of any screen analysis, required before "
            "running Test or MLE."
        )
        st.caption("Files must already be inside the data/input folder (mounted into the container).")

        available_files = list_available_files()

        if not available_files:
            st.warning("No files found in data/input. Copy your FASTQ and library files there first.")
        else:
            library_choice = st.selectbox("sgRNA library file (CSV)", available_files, key="library_choice")

            num_samples = st.number_input("Number of FASTQ samples", min_value=2, max_value=10, value=2, step=1)

            fastq_choices = []
            sample_labels = []
            for i in range(int(num_samples)):
                col1, col2 = st.columns([2, 1])
                fastq_choice = col1.selectbox(f"FASTQ file #{i + 1}", available_files, key=f"fastq_choice_{i}")
                label = col2.text_input(f"Label #{i + 1}", value=f"sample{i + 1}", key=f"label_{i}")
                fastq_choices.append(fastq_choice)
                sample_labels.append(label)

            count_input_problems = validate_count_inputs(library_choice, fastq_choices, sample_labels)
            for problem in count_input_problems:
                st.error(problem)

            count_output_prefix = st.text_input("Output prefix", value="mageck_run", key="count_output_prefix")
            count_prefix_ok = prefix_is_ready(count_output_prefix, "count_overwrite")

            ready_to_run_count = (
                    bool(fastq_choices)
                    and bool(library_choice)
                    and count_output_prefix.strip() != ""
                    and not count_input_problems
            )

            if st.button("Run mageck count", disabled=not (ready_to_run_count and count_prefix_ok)):
                count_work_dir = Path("data/pipeline_runs") / count_output_prefix
                count_work_dir.mkdir(parents=True, exist_ok=True)

                fastq_paths = [DATA_INPUT_DIR / f for f in fastq_choices]
                library_path = DATA_INPUT_DIR / library_choice

                with st.spinner("Running mageck count... this can take a while for large FASTQ files."):
                    count_result = run_mageck_count(
                        fastq_paths=fastq_paths,
                        sample_labels=sample_labels,
                        library_path=library_path,
                        output_dir=count_work_dir,
                        output_prefix=count_output_prefix,
                    )

                if not count_result.success:
                    st.error("mageck count failed. See log below.")
                    st.code(count_result.stderr or count_result.stdout)
                else:
                    st.session_state["pipeline_count_table"] = count_work_dir / f"{count_output_prefix}.count.txt"
                    st.session_state["pipeline_countsummary"] = count_work_dir / f"{count_output_prefix}.countsummary.txt"
                    st.session_state["last_count_labels"] = sample_labels

                    st.success("mageck count completed! Count table is ready for Run Test, Run MLE, or Comparisons.")
                    with st.expander("mageck count log"):
                        st.code(count_result.stdout + count_result.stderr)

    with sub_test:
        st.write(
            "`mageck test` uses the RRA algorithm to compare a treatment group against a control "
            "group, ranking genes by consistent depletion or enrichment of their sgRNAs. It produces "
            "the gene- and sgRNA-level significance results used in the Test Results plot. Best for a "
            "simple two-group comparison (one control vs. one treatment condition)."
        )

        available_files_test = list_available_files()

        test_count_source = st.radio(
            "Count table source",
            ["Use last count run", "Select from data/input"],
            key="test_count_source",
            horizontal=True,
        )

        if test_count_source == "Use last count run":
            if "pipeline_count_table" not in st.session_state:
                st.warning("No count table yet. Run mageck count in the Run Count tab first, or switch to 'Select from data/input'.")
                test_count_path = None
            else:
                test_count_path = st.session_state["pipeline_count_table"]
                st.caption(f"Using: {test_count_path}")
        else:
            test_count_choice = st.selectbox("Count table file", available_files_test, key="test_count_choice")
            test_count_path = DATA_INPUT_DIR / test_count_choice if test_count_choice else None

        use_observed_only_test = observed_only_option(test_count_path, key="test_observed_only")
        sample_labels_test = []
        if test_count_path is not None and Path(test_count_path).exists():
            sample_labels_test = count_sample_columns(pd.read_csv(test_count_path, sep="\t", nrows=1000))

        if sample_labels_test:
            control_labels = st.multiselect(
                "Control sample labels", options=sample_labels_test, key=f"test_control_labels::{test_count_path}"
            )
            treatment_labels = st.multiselect(
                "Treatment sample labels", options=sample_labels_test, key=f"test_treatment_labels::{test_count_path}"
            )
        else:
            if test_count_path is not None:
                st.warning("No sample columns found in this count table. Select a MAGeCK count table above.")
            control_labels, treatment_labels = [], []

        overlap = set(control_labels) & set(treatment_labels)
        test_output_prefix = st.text_input("Output prefix", value="mageck_test", key="test_output_prefix")
        test_prefix_ok = prefix_is_ready(test_output_prefix, "test_overwrite")
        ready_to_run_test = (
            test_count_path is not None
            and len(control_labels) > 0
            and len(treatment_labels) > 0
            and not overlap
            and test_output_prefix.strip() != ""
        )

        if overlap:
            st.error(f"These labels appear in both groups: {', '.join(overlap)}. A sample can't be both control and treatment.")
        elif not ready_to_run_test:
            st.info("Provide a count table and assign at least one control and one treatment label to continue.")

        if st.button("Run mageck test", disabled=not (ready_to_run_test and test_prefix_ok)):
            test_work_dir = Path("data/pipeline_runs") / test_output_prefix
            test_work_dir.mkdir(parents=True, exist_ok=True)

            test_input_path = test_count_path
            if use_observed_only_test:
                test_input_path = test_work_dir / f"{test_output_prefix}.observed.count.txt"
                observed_result = write_observed_count_table(test_count_path, test_input_path)
                st.caption(
                    f"Using {observed_result['kept']:,} observed sgRNAs "
                    f"({observed_result['removed']:,} never-observed sgRNAs removed)."
                )

            with st.spinner("Running mageck test..."):
                test_result = run_mageck_test(
                    count_table_path=test_input_path,
                    treatment_labels=treatment_labels,
                    control_labels=control_labels,
                    output_dir=test_work_dir,
                    output_prefix=test_output_prefix,
                )

            if not test_result.success:
                st.error("mageck test failed. See log below.")
                st.code(test_result.stderr or test_result.stdout)
            else:
                st.session_state["pipeline_gene_summary"] = test_work_dir / f"{test_output_prefix}.gene_summary.txt"
                st.session_state["pipeline_sgrna_summary"] = test_work_dir / f"{test_output_prefix}.sgrna_summary.txt"

                st.success("mageck test completed! Results ready in Results > Test Results.")
                with st.expander("mageck test log"):
                    st.code(test_result.stdout + test_result.stderr)

    with sub_mle:
        st.write(
            "`mageck mle` fits a statistical model across all samples at once, using a design matrix "
            "to describe your experimental conditions. It estimates a beta score per gene per "
            "condition, similar in spirit to the LFC from `mageck test`. Use this instead of "
            "`mageck test` when you have more than two groups, multiple treatments, or covariates "
            "you want to control for."
        )

        available_files_mle = list_available_files()

        if "pipeline_count_table" not in st.session_state and not available_files_mle:
            st.warning("No count table available. Run 'mageck count' in the Run Count tab first, or add files to data/input.")
        else:
            count_source = st.radio(
                "Count table source",
                ["Use last count run", "Select from data/input"],
                key="mle_count_source",
                horizontal=True,
            )

            if count_source == "Use last count run":
                if "pipeline_count_table" not in st.session_state:
                    st.warning("No count table yet.")
                    mle_count_path = None
                else:
                    mle_count_path = st.session_state["pipeline_count_table"]
                    st.caption(f"Using: {mle_count_path}")
            else:
                mle_count_choice = st.selectbox("Count table file", available_files_mle, key="mle_count_choice")
                mle_count_path = DATA_INPUT_DIR / mle_count_choice if mle_count_choice else None

            use_observed_only_mle = observed_only_option(mle_count_path, key="mle_observed_only")
            design_choice = st.selectbox("Design matrix file", available_files_mle, key="mle_design_choice")
            mle_output_prefix = st.text_input("Output prefix", value="mle_run", key="mle_output_prefix")
            mle_prefix_ok = prefix_is_ready(mle_output_prefix, "mle_overwrite")

            mle_ready = mle_count_path is not None and design_choice is not None and mle_output_prefix.strip() != ""

            if st.button("Run MAGeCK MLE", disabled=not (mle_ready and mle_prefix_ok)):
                mle_work_dir = Path("data/pipeline_runs") / mle_output_prefix
                mle_work_dir.mkdir(parents=True, exist_ok=True)
                design_path = DATA_INPUT_DIR / design_choice

                mle_input_path = mle_count_path
                if use_observed_only_mle:
                    mle_input_path = mle_work_dir / f"{mle_output_prefix}.observed.count.txt"
                    observed_result = write_observed_count_table(mle_count_path, mle_input_path)
                    st.caption(
                        f"Using {observed_result['kept']:,} observed sgRNAs "
                        f"({observed_result['removed']:,} never-observed sgRNAs removed)."
                    )

                with st.spinner("Running mageck mle..."):
                    mle_result = run_mageck_mle(
                        count_table_path=mle_input_path,
                        design_matrix_path=design_path,
                        output_dir=mle_work_dir,
                        output_prefix=mle_output_prefix,
                    )

                if not mle_result.success:
                    st.error("mageck mle failed. See log below.")
                    st.code(mle_result.stderr or mle_result.stdout)
                else:
                    st.session_state["pipeline_mle_gene_summary"] = mle_work_dir / f"{mle_output_prefix}.gene_summary.txt"
                    st.success("mageck mle completed! Go to Results > MLE Results to see the beta scores.")
                    with st.expander("mageck mle log"):
                        st.code(mle_result.stdout + mle_result.stderr)

elif section == "Quality Control":
    st.header("Quality Control")
    sub_mapping, sub_qc, sub_overview = st.tabs(["Mapping QC", "QC Report", "Sample Overview"])

    with sub_mapping:
        st.write(
            "Shows the read mapping rate and the number of sgRNAs with zero reads per sample, "
            "computed by `mageck count`. A low mapping rate or a high number of zero-count sgRNAs "
            "for a sample usually points to a sequencing, PCR, or library preparation problem."
        )

        source = st.radio(
            "Data source",
            ["Upload file", "Use last count run"],
            key="mapping_source",
            horizontal=True,
        )

        if source == "Use last count run":
            if "pipeline_countsummary" not in st.session_state:
                st.warning("No count table yet. Run mageck count in Pipeline > Run Count first, or switch to 'Upload file'.")
                count_df = None
            else:
                count_df = load_countsummary(st.session_state["pipeline_countsummary"])
                st.caption(f"Using: {st.session_state['pipeline_countsummary']}")
        else:
            uploaded_count_file = st.file_uploader("Upload countsummary.txt", type=["txt", "tsv"], key="countsummary")
            count_df = load_countsummary(uploaded_count_file) if uploaded_count_file is not None else None

        if count_df is not None:
            mapping_threshold = st.number_input(
                "Mapping rate warning threshold (%)",
                min_value=0.0,
                max_value=100.0,
                value=80.0,
                step=5.0,
                key="mapping_threshold",
                help="Heuristic cutoff, not an official MAGeCK criterion. Acceptable mapping rates depend on the library and the read structure.",
            )
            low_mapping = count_df[count_df["Percentage"] < mapping_threshold / 100]
            if not low_mapping.empty:
                st.warning(f"Samples below {mapping_threshold:.0f}% mapping: {', '.join(low_mapping['Label'])}")

            if "TotalsgRNAs" in count_df.columns:
                min_zero_fraction = (count_df["Zerocounts"] / count_df["TotalsgRNAs"]).min()
                if min_zero_fraction >= 0.3:
                    st.info(
                        f"Even the best sample has {min_zero_fraction:.0%} of sgRNAs with zero reads. This usually "
                        "means part of the library file was not used in this screen, which inflates the zero-count "
                        "plot and the GiniIndex column. Check Quality Control > QC Report, which can exclude "
                        "never-observed sgRNAs."
                    )

            mapping_fig = build_mapping_summary_plot(count_df, threshold=mapping_threshold / 100)
            st.session_state["fig_mapping"] = mapping_fig
            st.plotly_chart(mapping_fig, use_container_width=True)
            st.download_button(
                "Download mapping summary plot (PNG)",
                data=figure_to_png_bytes(mapping_fig),
                file_name="mapping_summary.png",
                mime="image/png",
            )

            zerocounts_fig = build_zerocounts_plot(count_df)
            st.session_state["fig_zerocounts"] = zerocounts_fig
            st.plotly_chart(zerocounts_fig, use_container_width=True)
            st.download_button(
                "Download zero-count plot (PNG)",
                data=figure_to_png_bytes(zerocounts_fig),
                file_name="zerocounts.png",
                mime="image/png",
            )

            st.subheader("Count summary table")
            st.dataframe(count_df, use_container_width=True)
        elif source == "Upload file":
            st.info("Upload a MAGeCK countsummary.txt file to get started.")

    with sub_qc:
        st.write(
            "Computes the Gini index and read-count distribution for one individual sample at a "
            "time, from the raw per-sgRNA count table. A high Gini index (uneven read distribution) "
            "or a distribution with many low-count sgRNAs can signal library or sequencing problems "
            "for that specific sample."
        )

        source = st.radio(
            "Data source",
            ["Upload file", "Use last count run"],
            key="qc_source",
            horizontal=True,
        )

        if source == "Use last count run":
            if "pipeline_count_table" not in st.session_state:
                st.warning(
                    "No count table yet. Run mageck count in Pipeline > Run Count first, or switch to 'Upload file'.")
                counts_qc_df = None
            else:
                counts_qc_df = pd.read_csv(st.session_state["pipeline_count_table"], sep="\t")
                st.caption(f"Using: {st.session_state['pipeline_count_table']}")
        else:
            uploaded_counts_qc_file = st.file_uploader(
                "Upload a per-sample count table (e.g. count.txt)", type=["txt", "tsv"], key="qc_counts"
            )
            counts_qc_df = pd.read_csv(uploaded_counts_qc_file,
                                       sep="\t") if uploaded_counts_qc_file is not None else None

        if counts_qc_df is not None and require_count_table(counts_qc_df, min_samples=1):
            sample_columns = count_sample_columns(counts_qc_df)
            id_column = "sgRNA" if "sgRNA" in counts_qc_df.columns else counts_qc_df.columns[0]

            observed_summary = summarize_observed(counts_qc_df, sample_columns, id_column=id_column)
            if observed_summary["unobserved"] > 0:
                st.warning(
                    f"{observed_summary['unobserved']:,} of {observed_summary['total']:,} sgRNAs "
                    f"({observed_summary['unobserved_fraction']:.1%}) have zero reads in every sample. "
                    "This usually means part of the library file (for example one half of a split "
                    "library) was not used in this screen."
                )
                with st.expander("Never-observed sgRNAs by ID prefix"):
                    st.dataframe(observed_summary["by_prefix"], use_container_width=True)

                if st.checkbox(
                        "Exclude never-observed sgRNAs from the analysis below",
                        value=True,
                        key="qc_exclude_unobserved",
                ):
                    counts_qc_df = filter_observed(counts_qc_df, sample_columns)
                    st.caption(f"Showing {len(counts_qc_df):,} sgRNAs after excluding never-observed ones.")

            count_column = st.selectbox("Sample", sample_columns)
            sample_counts = counts_qc_df[count_column]

            col1, col2, col3 = st.columns(3)
            col1.metric(
                "Gini (log2, as MAGeCK)",
                f"{compute_gini_index(sample_counts, log_scale=True):.3f}",
                help=(
                    "Same log transformation as the GiniIndex in the MAGeCK countsummary (MAGeCK uses ln(count + 1), "
                    "which gives the same index). MAGeCK's formula is larger by n / (n - 1), negligible for real "
                    "library sizes."
                ),
            )
            col2.metric(
                "Gini (raw counts)",
                f"{compute_gini_index(sample_counts):.3f}",
                help="Sensitive to a few dominant sgRNAs: values near 1 mean almost all reads sit in very few sgRNAs.",
            )
            col3.metric("sgRNAs with zero reads", f"{(sample_counts == 0).mean():.1%}")

            qc_fig = build_read_distribution_plot(counts_qc_df, count_column)
            st.session_state["fig_qc"] = qc_fig
            st.plotly_chart(qc_fig, use_container_width=True)
            st.download_button(
                "Download read distribution plot (PNG)",
                data=figure_to_png_bytes(qc_fig),
                file_name="read_distribution.png",
                mime="image/png",
            )

            st.subheader("Count table")
            st.dataframe(counts_qc_df, use_container_width=True)
        elif source == "Upload file":
            st.info("Upload a per-sample sgRNA count table to see the read distribution and Gini index.")

    with sub_overview:
        st.write(
            "Shows how all samples relate to each other at once: a correlation heatmap and a PCA "
            "plot. Useful to spot batch effects or mislabeled samples — replicates of the same "
            "condition should cluster together. Like the Replicate Correlation tab, this is a "
            "QC/reproducibility check, not biological validation of the screen."
        )

        uploaded_overview_file = st.file_uploader(
            "Upload a per-sample count table (e.g. count.txt)", type=["txt", "tsv"], key="overview_counts"
        )

        overview_df = pd.read_csv(uploaded_overview_file, sep="\t") if uploaded_overview_file is not None else None

        if overview_df is not None and require_count_table(overview_df):
            overview_df = apply_observed_filter(overview_df, key="overview_observed_only")
            numeric_columns = count_sample_columns(overview_df)

            selected_samples = st.multiselect(
                "Samples to include", numeric_columns, default=numeric_columns
            )
            log_transform_overview = st.checkbox(
                "Apply log2(count + 1) transform", value=True, key="overview_log_transform"
            )

            if len(selected_samples) < 2:
                st.warning("Select at least two samples to compare.")
            else:
                st.subheader("Correlation heatmap")
                overview_heatmap_fig = build_correlation_heatmap(
                    overview_df, selected_samples, log_transform=log_transform_overview
                )
                st.session_state["fig_overview_heatmap"] = overview_heatmap_fig
                st.plotly_chart(overview_heatmap_fig, use_container_width=True)
                st.download_button(
                    "Download correlation heatmap (PNG)",
                    data=figure_to_png_bytes(overview_heatmap_fig),
                    file_name="correlation_heatmap.png",
                    mime="image/png",
                )

                st.subheader("PCA")
                overview_pca_fig = build_pca_plot(
                    overview_df, selected_samples, log_transform=log_transform_overview
                )
                st.session_state["fig_overview_pca"] = overview_pca_fig
                st.plotly_chart(overview_pca_fig, use_container_width=True)
                st.download_button(
                    "Download PCA plot (PNG)",
                    data=figure_to_png_bytes(overview_pca_fig),
                    file_name="pca_plot.png",
                    mime="image/png",
                )
        else:
            st.info("Upload a per-sample sgRNA count table to see the sample overview.")

elif section == "Results":
    st.header("Results")
    sub_volcano, sub_mle_results, sub_consensus = st.tabs(["Test Results", "MLE Results", "Consensus"])

    with sub_volcano:
        source = st.radio(
            "Data source",
            ["Upload file", "Use last test run"],
            key="volcano_source",
            horizontal=True,
        )

        if source == "Use last test run":
            if "pipeline_gene_summary" not in st.session_state:
                st.warning("No test run yet. Run mageck test in Pipeline > Run Test first, or switch to 'Upload file'.")
                gene_df = None
            else:
                gene_df = load_or_report(
                    load_gene_summary, st.session_state["pipeline_gene_summary"], "the last test run's gene_summary"
                )
                st.caption(f"Using: {st.session_state['pipeline_gene_summary']}")
        else:
            uploaded_gene_file = st.file_uploader("Upload gene_summary.txt", type=["txt", "tsv"], key="gene_summary")
            gene_df = (
                load_or_report(load_gene_summary, uploaded_gene_file, "this gene_summary file")
                if uploaded_gene_file is not None
                else None
            )

        if gene_df is not None:
            col1, col2 = st.columns(2)
            fdr_threshold = col1.number_input("FDR threshold", value=0.05, min_value=0.0, max_value=1.0, step=0.01)
            lfc_threshold = col2.number_input("LFC threshold", value=1.0, min_value=0.0, step=0.1)

            volcano_fig = build_volcano_plot(gene_df, fdr_threshold=fdr_threshold, lfc_threshold=lfc_threshold)
            st.session_state["fig_volcano"] = volcano_fig
            st.plotly_chart(volcano_fig, use_container_width=True)
            st.download_button(
                "Download test results plot (PNG)",
                data=figure_to_png_bytes(volcano_fig),
                file_name="test_results_plot.png",
                mime="image/png",
            )
            st.caption(
                "Each gene is plotted with the smaller of its two one-sided FDRs (depletion or enrichment, "
                "calculated separately by MAGeCK) and the LFC of that same direction. This is not a corrected "
                "two-sided FDR. Ties choose depletion (neg), and the direction is set by FDR, not by the sign "
                "of the LFC. Non-significant genes also get a direction, which says nothing about a "
                "biological effect for non-hits."
            )
            zero_fdr_genes = int((gene_df["best_fdr"] == 0).sum())
            if zero_fdr_genes:
                st.caption(
                    f"{zero_fdr_genes:,} {'gene has' if zero_fdr_genes == 1 else 'genes have'} an FDR of exactly 0. "
                    "Because log10(0) is undefined, they are drawn one order of magnitude above the smallest "
                    "non-zero FDR in this file; this position is a display convention, not their value. Hover "
                    "over a point to see the true FDR."
                )

            st.subheader("Gene summary table")
            st.dataframe(gene_df, use_container_width=True)
        elif source == "Upload file":
            st.info("Upload a MAGeCK gene_summary.txt file to get started.")

    with sub_mle_results:
        mle_source = st.radio(
            "Data source",
            ["Upload file", "Use last MLE run"],
            key="mle_view_source",
            horizontal=True,
        )

        if mle_source == "Use last MLE run":
            if "pipeline_mle_gene_summary" not in st.session_state:
                st.warning("No MLE run yet. Run MLE in Pipeline > Run MLE first, or switch to 'Upload file'.")
                mle_df, mle_conditions = None, []
            else:
                mle_df, mle_conditions = load_or_report(
                    load_mle_gene_summary,
                    st.session_state["pipeline_mle_gene_summary"],
                    "the last MLE run's gene_summary",
                    empty=(None, []),
                )
                st.caption(f"Using: {st.session_state['pipeline_mle_gene_summary']}")
        else:
            uploaded_mle_file = st.file_uploader(
                "Upload MLE gene_summary.txt", type=["txt", "tsv"], key="mle_upload"
            )
            if uploaded_mle_file is not None:
                mle_df, mle_conditions = load_or_report(
                    load_mle_gene_summary, uploaded_mle_file, "this MLE gene_summary file", empty=(None, [])
                )
            else:
                mle_df, mle_conditions = None, []

        if mle_df is not None:
            fdr_methods = {"Permutation (fdr)": "fdr"}
            if any(col.endswith("|wald-fdr") for col in mle_df.columns):
                fdr_methods["Wald (wald-fdr)"] = "wald-fdr"

            fdr_method_label = st.radio("FDR method", list(fdr_methods), horizontal=True, key="mle_fdr_method")
            fdr_suffix = fdr_methods[fdr_method_label]
            if fdr_suffix == "wald-fdr":
                st.warning(
                    "Wald FDR can be over-optimistic with few replicates or sparse counts. "
                    "Confirm hits with another method (e.g. mageck test)."
                )

            mle_fdr_threshold = st.number_input(
                "FDR threshold", value=0.05, min_value=0.0, max_value=1.0, step=0.01, key="mle_fdr"
            )
            min_fdr = min(mle_df[f"{condition}|{fdr_suffix}"].min() for condition in mle_conditions)
            if min_fdr > mle_fdr_threshold:
                st.info(
                    f"With the {fdr_method_label} method the smallest FDR in this file is {min_fdr:.3f}, so no "
                    f"gene can pass the {mle_fdr_threshold} threshold. Permutation FDR without control sgRNAs "
                    "often stops at a floor like this. Try the Wald FDR (with caution) or re-run MLE with "
                    "control sgRNAs."
                )

            def count_below_threshold(condition):
                fdr_values = mle_df[f"{condition}|{fdr_suffix}"]
                return int((fdr_values < mle_fdr_threshold).sum()), int(fdr_values.notna().sum())

            if len(mle_conditions) < 2:
                single_condition = mle_conditions[0]
                n_sig, n_total = count_below_threshold(single_condition)
                st.metric(f"Genes with FDR < {mle_fdr_threshold} ({single_condition})", f"{n_sig:,} of {n_total:,}")
                st.caption(
                    f"This result has a single condition ({single_condition}), so beta scores are plotted "
                    "against significance. With two or more conditions, a beta vs. beta comparison is shown."
                )
                mle_fig = build_beta_score_plot(
                    mle_df, condition=single_condition, fdr_threshold=mle_fdr_threshold, fdr_suffix=fdr_suffix
                )
                st.session_state["fig_mle"] = mle_fig
                st.plotly_chart(mle_fig, use_container_width=True)
                st.download_button(
                    "Download beta score plot (PNG)",
                    data=figure_to_png_bytes(mle_fig),
                    file_name=f"beta_score_{single_condition}.png",
                    mime="image/png",
                )
            else:
                col1, col2 = st.columns(2)
                condition_x = col1.selectbox("X axis condition", mle_conditions, index=0)
                condition_y = col2.selectbox(
                    "Y axis condition", mle_conditions, index=min(1, len(mle_conditions) - 1)
                )

                if condition_x == condition_y:
                    st.warning("Select two different conditions to compare.")
                else:
                    metric_col1, metric_col2 = st.columns(2)
                    for metric_col, condition in ((metric_col1, condition_x), (metric_col2, condition_y)):
                        n_sig, n_total = count_below_threshold(condition)
                        metric_col.metric(f"Genes with FDR < {mle_fdr_threshold} ({condition})", f"{n_sig:,} of {n_total:,}")

                    mle_fig = build_beta_comparison_plot(
                        mle_df,
                        condition_x=condition_x,
                        condition_y=condition_y,
                        fdr_threshold=mle_fdr_threshold,
                        fdr_suffix=fdr_suffix,
                    )
                    st.session_state["fig_mle"] = mle_fig
                    st.plotly_chart(mle_fig, use_container_width=True)
                    st.download_button(
                        "Download beta comparison plot (PNG)",
                        data=figure_to_png_bytes(mle_fig),
                        file_name=f"beta_comparison_{condition_x}_vs_{condition_y}.png",
                        mime="image/png",
                    )

            st.subheader("MLE gene summary table")
            st.dataframe(mle_df, use_container_width=True)
        elif mle_source == "Upload file":
            st.info("Upload a MAGeCK MLE gene_summary.txt file to get started.")


    with sub_consensus:
        st.write(
            "Crosses the RRA (`mageck test`), MLE (`mageck mle`) and replicate-convergence results gene by "
            "gene and counts how many methods support each gene at the thresholds below. Use it to rank "
            "candidates, not to validate them: all methods use the same replicates."
        )

        rra_source = st.radio(
            "RRA results (mageck test)",
            ["Upload file", "Use last pipeline run", "Not used"],
            key="consensus_rra_source",
            horizontal=True,
        )
        consensus_rra = None
        if rra_source == "Upload file":
            rra_file = st.file_uploader("Upload gene_summary.txt (mageck test)", type=["txt", "tsv"], key="consensus_rra_upload")
            consensus_rra = (
                load_or_report(load_gene_summary, rra_file, "this gene_summary file (mageck test)")
                if rra_file is not None
                else None
            )
        elif rra_source == "Use last pipeline run":
            if "pipeline_gene_summary" in st.session_state:
                consensus_rra = load_or_report(
                    load_gene_summary, st.session_state["pipeline_gene_summary"], "the last test run's gene_summary"
                )
                st.caption(f"Using: {st.session_state['pipeline_gene_summary']}")
            else:
                st.warning("No mageck test run yet in this session.")

        mle_source = st.radio(
            "MLE results (mageck mle)",
            ["Upload file", "Use last MLE run", "Not used"],
            key="consensus_mle_source",
            horizontal=True,
        )
        consensus_mle, consensus_conditions = None, []
        if mle_source == "Upload file":
            mle_file = st.file_uploader("Upload gene_summary.txt (mageck mle)", type=["txt", "tsv"], key="consensus_mle_upload")
            if mle_file is not None:
                consensus_mle, consensus_conditions = load_or_report(
                    load_mle_gene_summary, mle_file, "this MLE gene_summary file (mageck mle)", empty=(None, [])
                )
        elif mle_source == "Use last MLE run":
            if "pipeline_mle_gene_summary" in st.session_state:
                consensus_mle, consensus_conditions = load_or_report(
                    load_mle_gene_summary,
                    st.session_state["pipeline_mle_gene_summary"],
                    "the last MLE run's gene_summary",
                    empty=(None, []),
                )
                st.caption(f"Using: {st.session_state['pipeline_mle_gene_summary']}")
            else:
                st.warning("No mageck mle run yet in this session.")


        consensus_condition, consensus_fdr_suffix = None, "fdr"
        if consensus_mle is not None:
            consensus_condition = st.selectbox("MLE condition", consensus_conditions, key="consensus_mle_condition")
            consensus_fdr_methods = {"Permutation (fdr)": "fdr"}
            if any(column.endswith("|wald-fdr") for column in consensus_mle.columns):
                consensus_fdr_methods["Wald (wald-fdr)"] = "wald-fdr"
            consensus_fdr_label = st.radio(
                "MLE FDR method", list(consensus_fdr_methods), horizontal=True, key="consensus_mle_method"
            )
            consensus_fdr_suffix = consensus_fdr_methods[consensus_fdr_label]

        conv_source = st.radio(
            "Replicate convergence",
            ["Not used", "Use last convergence run", "Upload CSV"],
            key="consensus_conv_source",
            horizontal=True,
        )
        consensus_conv = None
        if conv_source == "Use last convergence run":
            if "convergence_result" in st.session_state:
                consensus_conv = st.session_state["convergence_result"]
                run = st.session_state.get("convergence_run")
                if run:
                    st.caption(
                        f"Convergence run: counts {run['counts'] or 'uploaded file'}; "
                        f"controls {', '.join(run['controls'])}; replicates {', '.join(run['replicates'])}; "
                        f"min reads {run['min_reads']}; min fold {run['min_fold']:g}; "
                        f"control genes {', '.join(run['control_genes']) or 'none'}; "
                        f"{run['n_sgrnas']:,} convergent sgRNAs."
                    )
            else:
                st.warning("Run Comparisons > Replicate Convergence first; it keeps its last result in this session.")
        elif conv_source == "Upload CSV":
            conv_file = st.file_uploader(
                "Upload convergent_sgrnas.csv (downloaded from Replicate Convergence)", type=["csv"], key="consensus_conv_upload"
            )
            st.caption("No provenance recorded for an uploaded CSV.")
            if conv_file is not None:
                consensus_conv = pd.read_csv(conv_file)
                if "Gene" not in consensus_conv.columns:
                    st.error("This CSV has no 'Gene' column. Use the file downloaded from Replicate Convergence.")
                    consensus_conv = None

        col1, col2, col3, col4 = st.columns(4)
        rra_threshold = col1.number_input(
            "RRA FDR threshold", min_value=0.0, max_value=1.0, value=0.05, step=0.01, key="consensus_rra_fdr"
        )
        mle_threshold = col2.number_input(
            "MLE FDR threshold", min_value=0.0, max_value=1.0, value=0.05, step=0.01, key="consensus_mle_fdr"
        )
        min_convergent = col3.number_input(
            "Min convergent sgRNAs per gene", min_value=1, value=2, step=1, key="consensus_min_conv"
        )
        max_abs_beta = col4.number_input(
            "Max |beta| for MLE support",
            min_value=1.0,
            value=10.0,
            step=1.0,
            key="consensus_max_beta",
            help="Larger betas are flagged as unstable (usually near-zero counts in one sample) and do not count as support.",
        )

        if consensus_rra is None and consensus_mle is None and consensus_conv is None:
            st.info("Provide at least one result above to build the consensus table.")
        elif duplicate_genes := find_duplicate_genes(consensus_rra, consensus_mle):
            st.error(describe_duplicate_genes(duplicate_genes))
        else:
            for overlap_warning in gene_overlap_report(consensus_rra, consensus_mle, consensus_conv):
                st.warning(overlap_warning)
            consensus_table = build_consensus_table(
                rra_df=consensus_rra,
                mle_df=consensus_mle,
                convergent_df=consensus_conv,
                mle_condition=consensus_condition,
                mle_fdr_suffix=consensus_fdr_suffix,
                rra_fdr_threshold=rra_threshold,
                mle_fdr_threshold=mle_threshold,
                min_convergent_sgrnas=int(min_convergent),
                mle_max_abs_beta=max_abs_beta,
            )
            support_columns = [
                column for column in ("rra_support", "mle_support", "convergence_support") if column in consensus_table.columns
            ]

            metric1, metric2, metric3 = st.columns(3)
            metric1.metric("Genes supported by at least 1 method", f"{int((consensus_table['methods_supporting'] >= 1).sum()):,}")
            if len(support_columns) >= 2:
                metric2.metric("At least 2 methods", f"{int((consensus_table['methods_supporting'] >= 2).sum()):,}")
                metric3.metric("All methods", f"{int((consensus_table['methods_supporting'] == len(support_columns)).sum()):,}")

            filter_col1, filter_col2 = st.columns(2)
            min_methods = filter_col1.number_input(
                "Minimum supporting methods",
                min_value=0,
                max_value=len(support_columns),
                value=min(2, len(support_columns)),
                step=1,
                key="consensus_min_methods",
            )
            direction_filter = filter_col2.selectbox(
                "Direction", ["All", "enriched", "depleted", "mixed"], key="consensus_direction"
            )

            filtered_consensus = consensus_table[consensus_table["methods_supporting"] >= min_methods]
            if direction_filter != "All":
                filtered_consensus = filtered_consensus[filtered_consensus["consensus_direction"] == direction_filter]

            st.dataframe(filtered_consensus, use_container_width=True)
            st.caption(
                "mle_unstable marks genes whose |beta| exceeds the cap; they do not count as MLE support. "
                "'mixed' means the supporting methods disagree on direction. "
                "The RRA FDR is the smaller of the neg and pos one-sided FDRs (not a corrected two-sided FDR), "
                "and rra_direction follows that choice, not the sign of rra_lfc."
            )
            st.download_button(
                "Download consensus table (CSV)",
                data=filtered_consensus.to_csv(index=False),
                file_name="consensus_table.csv",
                mime="text/csv",
            )

elif section == "Comparisons":
    st.header("Comparisons")
    sub_replicates, sub_screen_comparison, sub_convergence = st.tabs(
        ["Replicate Correlation", "Screen Comparison", "Replicate Convergence"]
    )
    with sub_replicates:
        st.write(
            "Compares raw sgRNA read counts between two samples to check reproducibility. This is "
            "a QC/reproducibility metric, not evidence on its own that the screen worked "
            "biologically — low correlation between replicates of the same condition usually "
            "signals a technical problem (pipetting, contamination, low coverage)."
        )

        source = st.radio(
            "Data source",
            ["Upload file", "Use last count run"],
            key="replicates_source",
            horizontal=True,
        )

        if source == "Use last count run":
            if "pipeline_count_table" not in st.session_state:
                st.warning("No count table yet. Run mageck count in Pipeline > Run Count first, or switch to 'Upload file'.")
                counts_df = None
            else:
                counts_df = pd.read_csv(st.session_state["pipeline_count_table"], sep="\t")
                st.caption(f"Using: {st.session_state['pipeline_count_table']}")
        else:
            uploaded_counts_file = st.file_uploader(
                "Upload a per-sample count table (e.g. count.txt)", type=["txt", "tsv"], key="counts"
            )
            counts_df = pd.read_csv(uploaded_counts_file, sep="\t") if uploaded_counts_file is not None else None

        if counts_df is not None and require_count_table(counts_df):
            counts_df = apply_observed_filter(counts_df, key="replicates_observed_only")
            numeric_columns = count_sample_columns(counts_df)

            group_text = st.text_input(
                "Group each sample, comma-separated in the same order as the columns below "
                f"({', '.join(numeric_columns)}). Leave blank to skip grouping.",
                key="replicate_groups",
            )
            groups = [g.strip() for g in group_text.split(",")] if group_text.strip() else []

            suggest_pairs = len(groups) == len(numeric_columns) and len(groups) > 0
            if group_text.strip() and not suggest_pairs:
                st.warning(f"Expected {len(numeric_columns)} group labels, got {len(groups)}. Ignoring grouping.")

            if suggest_pairs:
                column_to_group = dict(zip(numeric_columns, groups))
                same_group_pairs = [
                    (a, b)
                    for i, a in enumerate(numeric_columns)
                    for b in numeric_columns[i + 1 :]
                    if column_to_group[a] == column_to_group[b]
                ]
                if same_group_pairs:
                    pair_labels = [f"{a} vs {b}" for a, b in same_group_pairs]
                    chosen_pair = st.selectbox("Suggested same-group pairs", pair_labels)
                    x_column, y_column = same_group_pairs[pair_labels.index(chosen_pair)]
                else:
                    st.info("No two samples share the same group label; falling back to manual selection.")
                    col1, col2 = st.columns(2)
                    x_column = col1.selectbox("Replicate 1", numeric_columns, index=0)
                    y_column = col2.selectbox("Replicate 2", numeric_columns, index=min(1, len(numeric_columns) - 1))
            else:
                col1, col2 = st.columns(2)
                x_column = col1.selectbox("Replicate 1", numeric_columns, index=0)
                y_column = col2.selectbox("Replicate 2", numeric_columns, index=min(1, len(numeric_columns) - 1))

            log_transform = st.checkbox("Apply log2(count + 1) transform", value=True)

            if x_column == y_column:
                st.warning("Select two different columns to compare.")
            else:
                replicate_fig = build_replicate_correlation_plot(
                    counts_df, x_column, y_column, log_transform=log_transform
                )
                st.session_state["fig_replicate"] = replicate_fig
                st.plotly_chart(replicate_fig, use_container_width=True)
                st.download_button(
                    "Download replicate correlation plot (PNG)",
                    data=figure_to_png_bytes(replicate_fig),
                    file_name="replicate_correlation.png",
                    mime="image/png",
                )

            st.subheader("Count table")
            st.dataframe(counts_df, use_container_width=True)
        elif source == "Upload file":
            st.info("Upload a per-sample sgRNA count table to compare replicates.")

    with sub_screen_comparison:
        st.write("Upload two gene_summary.txt files from different screens to compare gene-level results.")

        col1, col2 = st.columns(2)
        file1 = col1.file_uploader("Screen 1: gene_summary.txt", type=["txt", "tsv"], key="screen1")
        label1 = col1.text_input("Screen 1 label", value="Screen 1")
        file2 = col2.file_uploader("Screen 2: gene_summary.txt", type=["txt", "tsv"], key="screen2")
        label2 = col2.text_input("Screen 2 label", value="Screen 2")

        if file1 is not None and file2 is not None and label1 == label2:
            st.error("The two screens need different labels. Change 'Screen 1 label' or 'Screen 2 label'.")
        elif file1 is not None and file2 is not None:
            comparison_df1 = load_or_report(load_gene_summary, file1, "the Screen 1 gene_summary file")
            comparison_df2 = load_or_report(load_gene_summary, file2, "the Screen 2 gene_summary file")

            if comparison_df1 is not None and comparison_df2 is not None:
                fdr_threshold_comp = st.number_input(
                    "FDR threshold for significance", value=0.05, min_value=0.0, max_value=1.0, step=0.01,
                    key="comp_fdr"
                )

                merged = compare_gene_summaries(
                    comparison_df1, comparison_df2, fdr_threshold=fdr_threshold_comp, label1=label1, label2=label2
                )

                st.subheader("Concordance summary")
                st.write(merged["concordance"].value_counts())

                comparison_fig = build_screen_comparison_plot(merged, label1=label1, label2=label2)
                st.session_state["fig_comparison"] = comparison_fig
                st.plotly_chart(comparison_fig, use_container_width=True)
                st.download_button(
                    "Download comparison plot (PNG)",
                    data=figure_to_png_bytes(comparison_fig),
                    file_name="screen_comparison.png",
                    mime="image/png",
                )

                st.subheader("Merged gene table")
                st.dataframe(merged, use_container_width=True)
        else:
            st.info("Upload both gene_summary.txt files to compare.")

    with sub_convergence:
        st.write(
            "Finds sgRNAs that are enriched in every replicate of a condition relative to the controls, "
            "and genes whose independent sgRNAs converge on the same result. An sgRNA that expands "
            "hugely in only one replicate does not qualify, so this is robust to the clonal jackpots "
            "that can dominate gene-level tests."
        )

        source = st.radio(
            "Data source",
            ["Upload file", "Use last count run"],
            key="convergence_source",
            horizontal=True,
        )

        if source == "Use last count run":
            if "pipeline_count_table" not in st.session_state:
                st.warning("No count table yet. Run mageck count in Pipeline > Run Count first, or switch to 'Upload file'.")
                convergence_df = None
            else:
                convergence_df = pd.read_csv(st.session_state["pipeline_count_table"], sep="\t")
                convergence_source_label = str(st.session_state["pipeline_count_table"])
                st.caption(f"Using: {st.session_state['pipeline_count_table']}")
        else:
            uploaded_convergence_file = st.file_uploader(
                "Upload a per-sample count table (e.g. count.txt)", type=["txt", "tsv"], key="convergence_counts"
            )
            convergence_df = (
                pd.read_csv(uploaded_convergence_file, sep="\t") if uploaded_convergence_file is not None else None
            )
            convergence_source_label = uploaded_convergence_file.name if uploaded_convergence_file is not None else ""

        if convergence_df is not None and require_count_table(convergence_df, min_samples=3):
            convergence_df = apply_observed_filter(convergence_df, key="convergence_observed_only")
            sample_columns = count_sample_columns(convergence_df)
            id_column = "sgRNA" if "sgRNA" in convergence_df.columns else convergence_df.columns[0]
            gene_column = "Gene" if "Gene" in convergence_df.columns else convergence_df.columns[1]

            col1, col2 = st.columns(2)
            control_columns = col1.multiselect("Control samples", sample_columns, key="convergence_controls")
            replicate_columns = col2.multiselect("Replicates of the condition", sample_columns, key="convergence_replicates")

            col3, col4 = st.columns(2)
            min_reads = col3.number_input(
                "Minimum reads in every replicate", min_value=1, value=100, step=10, key="convergence_min_reads"
            )
            min_fold = col4.number_input(
                "Minimum fold over controls in every replicate",
                min_value=1.0,
                value=10.0,
                step=1.0,
                key="convergence_min_fold",
            )
            control_gene_text = st.text_input(
                "Control gene names (optional, comma-separated)",
                value="",
                key="convergence_control_genes",
                help=(
                    "Gene names that label control sgRNAs, for example Non-Targeting. Names are matched exactly "
                    "(ignoring case and surrounding spaces). Control sgRNAs are left out of the convergent-gene "
                    "results and of the chance expectation."
                ),
            )

            if set(control_columns) & set(replicate_columns):
                st.error("A sample can't be both a control and a replicate.")
            elif len(control_columns) == 0 or len(replicate_columns) < 2:
                st.info("Select at least one control sample and two replicates to continue.")
            elif zero_read_columns := [
                column for column in control_columns + replicate_columns if convergence_df[column].sum() == 0
            ]:
                st.error(
                    "These selected columns have no reads, so they cannot be depth-normalized: "
                    f"{', '.join(zero_read_columns)}. Deselect them to continue."
                )
            else:
                convergent_all = find_convergent_sgrnas(
                    convergence_df,
                    control_columns,
                    replicate_columns,
                    min_reads=int(min_reads),
                    min_fold=float(min_fold),
                    id_column=id_column,
                    gene_column=gene_column,
                )
                control_names = parse_gene_names(control_gene_text)
                convergent_df, convergent_controls = split_control_genes(convergent_all, control_names, gene_column)
                library_df, library_controls = split_control_genes(convergence_df, control_names, gene_column)
                summary = summarize_gene_convergence(convergent_df, library_df, gene_column=gene_column)
                st.session_state["convergence_result"] = convergent_df.rename(columns={gene_column: "Gene"})
                st.session_state["convergence_run"] = {
                    "counts": convergence_source_label,
                    "controls": list(control_columns),
                    "replicates": list(replicate_columns),
                    "min_reads": int(min_reads),
                    "min_fold": float(min_fold),
                    "control_genes": control_names,
                    "n_sgrnas": len(convergent_df),
                }

                if control_names:
                    not_found = unmatched_control_names(convergence_df, control_names, gene_column)
                    if not_found:
                        st.warning(f"These control gene names were not found in the count table: {', '.join(not_found)}.")
                    if len(library_controls) > 0:
                        matched = ", ".join(sorted(library_controls[gene_column].astype(str).unique()))
                        st.caption(
                            f"Excluded {len(library_controls):,} control sgRNAs ({matched}). "
                            f"{len(convergent_controls):,} of {len(library_controls):,} control sgRNAs also pass the "
                            f"thresholds ({len(convergent_controls) / len(library_controls):.1%})."
                        )

                metric1, metric2, metric3 = st.columns(3)
                metric1.metric("Convergent sgRNAs", f"{summary['n_sgrnas']:,}")
                metric2.metric("Same-gene pairs observed", f"{summary['observed_pairs']:,}")
                metric3.metric("Expected by chance", f"{summary['expected_pairs']:.4f}")
                st.caption(
                    "The expected value assumes the convergent sgRNAs were picked uniformly at random from "
                    "the library. It is a reference, not a formal p-value, so try several thresholds."
                )

                st.subheader("Genes with 2+ convergent sgRNAs")
                if summary["genes"].empty:
                    st.info("No gene has two or more convergent sgRNAs with these thresholds.")
                else:
                    st.dataframe(summary["genes"], use_container_width=True)

                st.subheader("Convergent sgRNAs")
                st.dataframe(convergent_df, use_container_width=True)
                st.download_button(
                    "Download convergent sgRNAs (CSV)",
                    data=convergent_df.to_csv(index=False),
                    file_name="convergent_sgrnas.csv",
                    mime="text/csv",
                )
        elif source == "Upload file":
            st.info("Upload a per-sample sgRNA count table to look for convergent sgRNAs.")