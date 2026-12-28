"""Build a fixed-order, timestamp-independent ZIP for the compact evidence audit."""
import argparse
from hashlib import sha256
from pathlib import Path
import zipfile


ROOT = Path(__file__).resolve().parents[2]
SUBDIR = Path("benchmark_tools/recall_campaign")
MODULES = """boundary_table checkpoints common confirmation_summary endpoint_tables factorial_summary
    final_scores matched_frontiers matched_overlap panel aggregate_stability portable_audit precision_headroom report
    screen_report sim_compare_report sim_loss_report specimen_links standalone_check
    stage_ledger tier_report wheel_check stage_costs campaign_drift reserve_panel simulate_check
    synthetic_pairs validation_register precision_balance functional_balance report_cards recall_points
    reference_influence function_summary risk_balance length_budget package_coverage
    burst_panel order_panel dense_cases expansion_summary expansion_policy
    expansion_intervals expansion_marker_support guide_balance functional_channels support_balance
    raw_score direct_groups direct_qfo raw_compare
    second_balance
    second_limits
    direct_bound
    dense_pairs dense_errors dense_inventory broad_report broad_precision broad_contributions
    branch_summary copy_account copy_effects
    group_examples group_limits group_readback profile_scope
    group_interaction
    product_effects product_gaps
    root_effects
    representations representation_summary representation_audit
    stock_summary
    transfer_products
    screen_collisions price_check
    path_balance
    score_balance
    copy_factorial
    copy_joint copy_guide_effects
    scores split_limit exchange_summary taxon_sensitivity bridge_panel bridge_check
    joint_omissions omission_check
    guide_summary path_effects
    tie_effects
    phase_effects
    recovery_margin margin_certificate
    donor_effects
    split_certificate witness_effects component_limit component_effects median_effects
    tree_order_summary repeat_summary repeat_alternate_summary
    joint_targets joint_certificate
    order_summary
    repeat_final_summary
    partition_effects
    unavoidable_effects
    consequence_effects
    paired_requirements requirements_readback
    origin_summary
    source_package
    input_replay input_summary
    yeast_summary
    yeast_composition
    release_products
    startup_cost
    overlap_units overlap_check
    guard_receipts
    anchor_changes anchor_intervals
    direct_contrasts
    storage_check ablation_archive feature_archive
    of_lengths""".split()
TABLES = """AGGREGATES BENCHMARK_SUMMARY TRACE_coverage TRACE_evidence TRACE_flow TRACE_lost
    R134_scores R135_scores R135_intervals R135_remaining R149_scores R150_scores R150_paired
    R151_scores R152_scores R152_paired R156_history R157_history R158_scores R158_paired R158_context
    R164_channels R166_clusters R166_changes R166_concentration R178b_controls R179_plan R179_records
    R179_ratios R179_summary R179_paired R179_across_cpus R179_stages R222_ledger R273b_points
    R330_scores R330_uncertainty R492_audit R493_methods R493_deltas R510_scores R511_intervals
    R530_scores R531_attribution R560b_bounds R561_opportunity R562_check R613_archived
    R613_archive_summary R613_attribution R644c_origins R644c_traits R645_counts R646_limits
    R648_targets R648_inputs R649_stages R649_misses R649_sources R650_plan R653_overlap
    R653_scores R654_contrasts R654_shared R657b_builds R658_replay R667_inventory R668_agreement
    R668_scores R668_units R669_deltas R669_frequency R670_spectrum R670_overlaps R671_inputs
    R671_margins R672_losses R678_units R679_envelope R694b_units R694b_sources
    R695_estimates R695_changes R695_deletions R696_inputs R696_products R697_links
    R699_bins R699_proof R700_bins R700_proof R701_evidence R701_conditions
    R710b_bins R710b_proof R178b_stages R222_stages R711_cli R711_timers R711_kernels
    R711_passes R712_inclusive R712_recovery R712_diagnostics R713_drift
    confirmation_generation confirmation_design R714_cases R715_cases R716b_counts R717_replay
    R150_conditions R152_conditions R175_scores R175_identity R175_composition
    R466_intervals R466_strata R487_intervals R487_scores R487_contrasts
    R645_envelopes R645_examples R645_sources R646_targets
    R806_omissions R807_collisions
    R719_contrasts R720a_moves R720b_balance R721_functional R162_strata
    R723b_inventory R724_inventory R725_cases R726_replay R729_labels R730_paths
    R180_comparisons R180_concentration R732_roster R732_examples R732_events R733_omissions
    R734_species R734_scores R735_coverage R735_overlap TRACE_strata
    R737_matched R737_tips R737_census R737_design R738_contrasts R739_lengths
    R739_cells R740_limits R740_evidence R740_averages
    R304_scores R304_intervals R310_space
    R163_tests R163_coverage R539_tests R539_coverage R745_tests
    R702_plan R703_studies R703_loci R750_inventory
    R659_sources R660_jobs R660_trees R661_jobs R661_trees R662_jobs R662_cells R662_differences
    R663_jobs R663_guides R664_jobs R664_guides R665_jobs R665_cells R665_differences R665_effects
    R666b_jobs R747a_pairs R747b_pairs R747_native R748_guides R748_breakdown
    R773_union R773_scores R773_common R773_cells R774_transitions R774_channels
    R053_jobs R327_jobs R769b_jobs R769b_joins R776_binding R776_counts R776_levels
    R777_pairs R777_function
    R756_jobs R756_scores R756_policy R757_effects R758_proof R758_units R759_intervals
    R760_sources R760_markers R760_topology R761_support R761_splits R762_counts R762_calls R763_balance
    R826_sources R827_scores R827_jobs R828_labels R829_check
    R327_identity R810_parity R832_design R832_targets R833_positives R833_errors R834b_scope
    R834b_channels R834b_room
    R838_margins R839_units R840_limits R840_summary
    R842_inventory R843_choice R843_units R844_summary
    R704_attempts R705_attempts R706_scores R706_changes R706_support R706_origins R707_effects
    R707_changes R707_support R751_cases R752_counts R753_verified R755_origins R765_capacity
    R765_overview R766_channels R766_bounds R786_bindings R786_layers R786_moves R787_effects
    R788b_bins R789_layers R789b_incidence R790_cost R790_rescue R792_attempts R793_scores R793_trees
    R793_changes R793_channels R794_effects R794_trees
    R864_inventory R865_scope R865_timing R867_units R867_profiles R868_outputs R869_limits
    R869_guards R869_units R870_verified R871_closure R874_scope R874_profiles R874_units R874_arms
    R875_examples
    R876_links R877_interaction
    R882_inventory R882_units R882_paths R883_scores R883_contrasts R884_positive R884_negative
    R885_losses
    R886_inventory R886_units R887_effects
    R781_inputs R782_attempts R783_artifacts R783_scores R783_contrasts R784_overview R784_effects
    R784_contrasts R888_first
    R742c_replay R742c_layers R742c_jobs R743_replay R743_layers R743_jobs R743a_jobs R743b_jobs
    R836_jobs R808_boundary R835_boundary R835_changes R890b_boundary R890b_layers R837a_parity
    R837a_blocks R837b_parity R837b_blocks R889b_counts R889b_details R744_exclusions R744_inventory
    R744_observations R862_attempts R862_pairs R873_attempts R873_events R880_outcomes
    R708_jobs R708_checks R767_checks
    R902_contrasts R902_jobs
    R009_scores R013_scores R015_scores R016_scores R0180_scores R0181_scores R019_scores R0200_scores
    R0201_scores R0210_scores R0211_scores R022_scores R024_scores R026_scores R031_scores
    R033c_scores R040_scores R041_scores R043_scores R046_scores R054_scores R055_scores R056_scores
    R057_scores R058_scores R059_scores R060_scores R062_scores R063_scores R064_scores R065_scores
    R066_scores R067_scores R068_scores R069_scores R071b_scores R072b_scores R073b_scores
    R074b_scores R075b_scores R076_scores R077_scores R078_scores R079_scores R080_scores R081_scores
    R084_scores R085_scores R086_scores R089_scores R090_scores R093_scores R094_scores R095_scores
    R104_scores R110_scores R113_scores R118_scores R132_scores R169_scores R186_scores R189_scores
    R192_scores R202_scores R203_scores R208_scores R209_scores R211_scores R220_scores R224_scores
    R231_scores R236_scores R241_scores R243_scores R245_scores R245p_scores R247_scores R249_scores
    R256_scores R261_scores R263_scores R272_scores R276_scores R280_scores R282_scores R286_scores
    R299_scores R300_scores R306_scores R313_scores R314_scores R338_scores R351_scores R379_scores
    R396_scores R402_scores R405_scores R407_scores R408_scores R426_scores R428_scores R433_scores
    R441_scores R442_scores R455_scores R457_scores R470_scores R489_scores R495_scores R529_scores
    R534_scores R546_scores R554_scores R559_scores R566_scores R569_scores R573_scores R574_scores
    R577_scores R578_scores R585_scores R586_scores R593_scores R599a_scores R599b_scores R601_scores
    R602_scores R609_scores R617_scores R619_scores R620_scores R629_scores R631_scores R637_scores
    R642_scores R907_frontiers R907_summary R907_omissions R907_leaders R908_checks
    R904_counts R904_paths R904_stages R904_grid R905_effects R905_contributions
    R900_scores R900_checks R901_counts R901_effects
    R892_replay R892_layers R892_jobs R893_blocks R893_stages R893_parity R893_jobs
    R795_plans R795_sizes R797_trees R798_trees R799_trees R800_audit R800_flows R800_scores
    R800_units R801_effects R797_jobs R798_jobs R799_jobs R800_jobs R801_jobs
    R802_jobs R803_jobs R804_jobs R805_jobs R805_native
    R818_plan R819_guides R820_guides R821_guides R822_guides R823_guides R824_audit R824_scores
    R824_units R824_moves R825_effects R818_jobs R819_jobs R820_jobs R821_jobs R822_jobs R823_jobs
    R824_jobs R825_jobs
    R162_sensitivity R919a_jobs R919_jobs R919_counts R920_jobs R920_contrasts R922_jobs R922_audit
    R922_scores R922_units R923_jobs R923_panel R923_effects R923_paired R924_jobs R924_checks
    R942_jobs R942_contrasts R942_protection R943_jobs R943_checks
    R926_audit R926_jobs R926_scores R926_units R926_work R927_audit R927_jobs R927_scores R927_work
    R928_effects R928_jobs R928_panel R928_stress R928_work R930_audit R930_graph R930_jobs
    R930_scores R930_units R931_checks R931_jobs R931_parts R932_effects R932_jobs R932_paired
    R932_panel
    R896_jobs R896_attempts R897_jobs R897_artifacts R897_distances R897_scores R898_jobs R898_details
    R898_effects
    R934_counts R934_audit R934_jobs R935_coverage R935_jobs R935_scores R935_units R936_effects
    R936_jobs R936_paired R936_panel
    R974_margins R974_jobs R975_checks R975_jobs
    R938_audit R938_jobs R938_rounds R938_scores R938_units R939_checks R939_jobs R940_effects
    R940_jobs R940_paired R940_panel
    R811_plan R812_response R813_response R814_response R815_response R816_audit R816_scores
    R816_units R816_changes R816_overlap R817_effects R811_jobs R812_jobs R813_jobs R814_jobs
    R815_jobs R816_jobs R817_jobs
    R771_ranking R909_design R910_jobs R910_masks R910_units R911_endpoints R911_jobs R911_levels
    R911_limits R912_checks R912_jobs R914_audit R914_jobs R914_scores R914_units R915_audit R915_jobs
    R915_scores R916_effects R916_endpoints R916_jobs R916_panel R945_census R945_jobs R946_challenge
    R946_jobs R946_runs R947_effects R947_jobs R949_audit R949_jobs R949_rounds R949_scores R949_units
    R950_checks R950_jobs R950_overlap R951_effects R951_jobs R951_paired R951_panel R953_audit
    R953_checks R953_jobs R953_labels R953_scores R953_summary R953_units R954_exposure R954_jobs
    R954_limits R955_effects R955_jobs R955_paired R955_panel R957_challenge R957_jobs R957_runs
    R958_effects R958_jobs R964_jobs R964_profiles R964_work R965_evidence R965_jobs R966_coverage
    R966_jobs R966_scores R966_units R967_effects R967_jobs R967_paired R967_panel R967_work
    R969_cases R969_grid R969_jobs R969_plans R970_attempts R970_jobs R971_artifacts R971_contrasts
    R971_jobs R971_scores R972_jobs R972_order R972_residuals R972_scope R979_jobs R979_results
    R989_endpoints R989_profiles R989_goals R989_jobs R990_checks R990_jobs
    R984_runs R984_jobs R985_effects R985_jobs
    R986_runs R986_challenge R986_jobs R987_effects R987_jobs
    R992_jobs R992_cells R993_paths R993_donors R993_movements R993_jobs
    R995_jobs R995_rounds R995_audit R995_scores R995_units R996_jobs R996_checks R996_overlap
    R996_cells R997_jobs R997_panel R997_effects R997_paired R997_attrition
    R1000_jobs R1000_scores R1000_audit R1000_units R1000_rounds R1001_jobs R1001_checks R1001_origins
    R1002_jobs R1002_panel R1002_effects R1002_paired R1002_origins
    R1004_jobs R1004_joint R1004_rates R1004_patterns R1005_jobs R1005_checks
    R1007_examples R1007_jobs
    R1019_proofs R1019_transitions R1019_jobs R1020_jobs R1020_shares R1020_routes
    R1021_jobs R1021_builds
    R1022_comparator R1022_downloads R1022_files R1022_jobs R1023_inputs R1023_jobs R1024_provider
    R1024_jobs R1025_designs R1025_inventory R1025_jobs
    R1013_jobs R1013_exact R1013_changes R1014_jobs R1014_checks R1014_classes R1015_jobs
    R1015_profiles R1015_units R1015_scores R1015_changes R1016_jobs R1016_effects
    R1027_jobs R1027_pairs R1028_jobs R1028_burden R1028_strata R1028_precision
    R540_plan R542_jobs R542_records R542_stages R977_jobs R977_products
    R614_plan R615_jobs R615_records R615_stages R615_pairs R615_summary R978_jobs R978_blocks
    R978_ratios
    R1033_jobs R1033_panels R1033_families R1033_cells R1033_printed R1037_jobs R1037_joins
    R1037_panels R1037_cells R1034_jobs R1034_scores R1034_deltas R1034_article R1035_jobs
    R1035_checks R1035_references
    R960a_jobs R959_contract R959_jobs R960_jobs R960_tests R960_coverage R961_jobs R961_tests
    R961_sources R962_products R962_launch R998_jobs R998_products R998_suites
    R1039_jobs R1039_inputs R1039_anchors R1040_changes R1040_components R1040_jobs R1041_jobs
    R1041_intervals R1041_scope R1041_signs
    R1043_jobs R1043_checks
    R1009_plan R1009_records R1009_stages R1010_scientific R1010_jobs R1011_jobs R1011_outputs
    R1011_resources R1011_ratios
    R1042_jobs R1042_copies R1042_tree R1044_jobs R1044_files R1046_jobs R1046_files
    R1047_jobs R1047_branches R1047_species R1047_families
    R1031_jobs R1031_products""".split()
SIMULATION = """__init__.py benchmark_production.py prepare_simulation_panel.py run_zombi_seeded.py
    prepare_ygob_validation.py audit_ygob_overlap.py orthobench_stage_diagnostics.py
    run_simulation_generation.py zombi_truth.py derive_simulation_conditions.py simulation_conditions.py
    speed_campaign/confirmation.py speed_campaign/PROTOCOL.md
    results/PUBLICATION_VARIABLE_LENGTH_PROTOCOL_20260916.md""".split()
DOCS = ["BEST_CONFIG.json","R138_frozen.json","R540_frozen.json","REPORT.md","REPRODUCE.md","AUDIT.md",
        "BROAD_PROTOCOL.md",
        "RAW_CHECK.md",
        "DIRECT_LIMITS.md",
        "REFINEMENT_DIAGNOSTIC.md","COPY_DOWNSTREAM.md",
        "GROUP_CONSTRAINTS.md","GROUP_FEASIBILITY.md",
        "PRODUCT_PATHS.md",
        "REPRESENTATION_PROTOCOL.md",
        "LOOKUP_CHALLENGE.md",
        "PRECISION_PRICE.md",
        "SEARCH_PATHS.md",
        "SCORE_STRESS.md",
        "COPY_QFO.md",
        "COPY_GUIDES.md",
        "TAXON_INFLUENCE.md","ANCESTRAL_BRIDGES.md",
        "FAMILY_PERTURBATIONS.md",
        "SINGLE_GUIDE_COST.md","PATH_QUARTETS.md",
        "TIE_EXPOSURE.md",
        "COPY_PHASE.md",
        "RECOVERY_MARGIN.md",
        "DONOR_PRUNING.md",
        "COPY_RECOVERY.md","COPY_RECOVERY_ROOTS.md",
        "SPLIT_AGREEMENT.md","FAMILY_EXCHANGE.md","HIT_AGREEMENT.md","GUARD_RELEASE.md","COMPACT_ORDER.md","DUAL_WITNESSES.md","COMPONENT_WITNESSES.md","MEDIAN_BOUNDARY.md","TREE_ORDER.md",
        "JOINT_TARGETS.md",
        "PARTITION_PATHS.md",
        "UNAVOIDABLE.md",
        "SUPPORTED_COMPLETION.md",
        "PAIRED_REQUIREMENTS.md",
        "METHOD_EXAMPLES.md",
        "METHOD_MAP.md",
        "DIRECT_WINDOW.md","YEAST_EXPOSURE.md",
        "PAIR_ORIGINS.md",
        "R961_frozen.json",
        "INPUT_REPLAY.md",
        "YEAST_MIX.md",
        "FINAL_COHORTS.md",
        "README.md",
        "ORTHOBENCH_UNITS.md","CONTINUED_GROUPS.md",
        "GENE_PRECISION.md"]

PLOTS = Path("manuscript/orthohmm2_recovery")
PLOT_MODULES = """aggregate conditions evidence expansion families frontiers legend losses
    direct_panel narrative overview plate_book plates price_panel publication_package review_document
    review_plates scaling search_panel simulation_panel supplement_methods tables taxon_panel
    test_narrative test_publication_package test_review_document transfer verify_book verify_supplement verify_tables
    workflow""".split()
PRIOR = Path("manuscript/orthohmm2_nar_20261220")
STYLE = Path("manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201")
LAYOUT = """Family0022538.json build_hmm_frontier_manuscript.py build_iris_figures.py
    build_iris_supplement.py figure_style.py illustrated_workflow.py matched_comparator_scores.py
    supplement_data.py generation_repeats.tsv""".split()


def plot_paths():
    yield PLOTS/"README.md"
    for name in PLOT_MODULES:
        yield PLOTS/(name+".py")
    for name in ("figure1.py", "Table_S1.tsv", "Table_S2.tsv", "Table_S3.tsv", "Table_S4.tsv"):
        yield PRIOR/name
    for name in LAYOUT:
        yield STYLE/name


def paths():
    yield Path("benchmark_tools/results/matched_comparator_panel_final_20261219/benchmark_precision_recall_f1.tsv")
    yield from plot_paths()
    for name in SIMULATION:
        yield Path("benchmark_tools")/name
    for k in DOCS:
        yield SUBDIR/k
    for name in MODULES:
        yield SUBDIR/(name+".py")
    for name in TABLES:
        yield SUBDIR/(name+".tsv")


def files():
    names = list(paths())
    if len(set(names))!=len(names):
        raise ValueError("Duplicate payload")
    for p in sorted(names):
        file = ROOT/p
        if not file.is_file() or file.resolve()!=file or file.suffix not in (".py",".tsv",".json",".md"):
            raise ValueError(("Need regular text file",p))
        data = file.read_bytes()
        if any(mark in data for mark in (b"\0",b"/mnt/",b"/home/",b"/tmp/")):
            raise ValueError(("Nonportable file",p))
        yield p.as_posix(),data
    yield "README.md",(ROOT/SUBDIR/"AUDIT.md").read_bytes()


def add(archive,name,data):
    item = zipfile.ZipInfo(name)
    item.external_attr = 0o100644<<16
    item.create_system = 3
    archive.writestr(item,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)


def build(dest):
    payload = list(files())
    manifest = "".join(f"{sha256(data).hexdigest()}  {name}\n" for name,data in payload)
    with zipfile.ZipFile(dest,"x") as archive:
        for name,data in payload:
            add(archive,name,data)
        add(archive,"SHA256SUMS",manifest.encode())
    print(len(payload),"files + SHA256SUMS",sha256(dest.read_bytes()).hexdigest(),dest.name)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("destination",type=Path)
    build(p.parse_args().destination)
