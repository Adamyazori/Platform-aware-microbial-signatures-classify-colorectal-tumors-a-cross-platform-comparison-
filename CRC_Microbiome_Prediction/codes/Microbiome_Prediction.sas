/* CRC microbiome prediction: WGS and RNA-seq */
/* Set the input data directory before running. */
%let path=/your/path/to/data;

/* WGS analysis */

/* Microbiome Analysis Step 1: Import WGS Metadata */

proc import datafile="&path./metadata_from_wgs_complete_ps.csv"
    out=wgs_metadata
    dbms=csv
    replace;
    guessingrows=max;
run;

/* Check dataset structure */
proc contents data=wgs_metadata;
run;

/* View first 20 observations */
proc print data=wgs_metadata(obs=20);
run;

/* Step 2: Check WGS Sample Distribution */

proc freq data=wgs_metadata;
    tables Condition;
    tables 'Tissue.Type'n;
    tables 'Tissue.Type'n * Condition;
run;

/* Step 3: Import WGS Relative Abundance Data */

proc import 
    datafile="&path./otu_relative_abundance_from_wgs_complete_ps.csv"
    out=wgs_abundance
    dbms=csv
    replace;
    guessingrows=max;
run;

proc contents data=wgs_abundance;
run;

proc print data=wgs_abundance(obs=10);
run;

/* Step 1: Look at the first 10 microbes
   and a few WGS samples */

proc print data=wgs_abundance(obs=10);
    var VAR1 
        ERR3517262 
        ERR3517263 
        ERR3517264 
        ERR3517265 
        ERR3517266;
run;

/* Step 4: Check Sample ID Matching WGS Metadata vs WGS Abundance */

/* Get sample IDs from WGS abundance variable names */
proc contents data=wgs_abundance
    out=wgs_abund_vars(keep=name varnum)
    noprint;
run;

/* Remove VAR1 because it is the microbial feature ID */
data wgs_abund_ids;
    set wgs_abund_vars;
    where upcase(name) ne "VAR1";
    SampleID = name;
    keep SampleID;
run;

/* Get sample IDs from metadata */
data wgs_meta_ids;
    set wgs_metadata;
    SampleID = Run;
    keep SampleID;
run;

/* Sort both */
proc sort data=wgs_abund_ids nodupkey;
    by SampleID;
run;

proc sort data=wgs_meta_ids nodupkey;
    by SampleID;
run;

/* Compare */
data wgs_id_check;
    merge wgs_meta_ids(in=in_meta)
          wgs_abund_ids(in=in_abund);
    by SampleID;

    if in_meta and in_abund then Status = "Matched";
    else if in_meta and not in_abund then Status = "Metadata only";
    else if in_abund and not in_meta then Status = "Abundance only";
run;

/* Count matched and unmatched IDs */
proc freq data=wgs_id_check;
    tables Status;
run;

/* Show any problem IDs */
proc print data=wgs_id_check noobs;
    where Status ne "Matched";
run;

/* Step 5: Import WGS Taxonomy Table */

proc import
    datafile="&path./tax_table_from_wgs_complete_ps.csv"
    out=wgs_tax
    dbms=csv
    replace;
    guessingrows=max;
run;

proc contents data=wgs_tax;
run;

proc print data=wgs_tax(obs=10);
run;

/* Step 6: Calculate Mean Relative Abundance WGS - WITH FF (All 923 Samples) */

data wgs_mean_abundance;
    set wgs_abundance;

    /* Mean abundance across all 923 WGS samples */
    Mean_Abundance = mean(of _numeric_);

    /* Rename microbial ID for clarity */
    Microbe_ID = VAR1;

    keep Microbe_ID Mean_Abundance;
run;

/* Rank microbes from highest to lowest mean abundance */
proc sort data=wgs_mean_abundance
          out=wgs_abundance_ranked;
    by descending Mean_Abundance;
run;

/* Look at the 30 most abundant microbes */
proc print data=wgs_abundance_ranked(obs=30) noobs;
    var Microbe_ID Mean_Abundance;
    title "Top 30 Most Abundant Microbial Features - WGS With FF";
run;

title;

/* Step 7: Add Taxonomy Information to WGS Ranking */

proc sort data=wgs_abundance_ranked;
    by Microbe_ID;
run;

proc sort data=wgs_tax;
    by VAR1;
run;

data wgs_ranked_tax;
    merge wgs_abundance_ranked(in=a)
          wgs_tax(rename=(VAR1=Microbe_ID));
    by Microbe_ID;
    if a;
run;

/* Sort back from highest to lowest abundance */
proc sort data=wgs_ranked_tax;
    by descending Mean_Abundance;
run;

/* Show Top 20 */
proc print data=wgs_ranked_tax(obs=20) noobs;
    var Microbe_ID
        Mean_Abundance
        Genus
        Species;
    title "Top 20 Most Abundant Microbes - WGS With FF";
run;

title;

/* Step 8A: Save Top 20 Microbes WGS - WITH FF */

data wgs_top20;
    set wgs_ranked_tax(obs=20);

    Rank = _N_;
    Microbe_Name = cats("M", Rank);

    keep Rank Microbe_Name Microbe_ID
         Mean_Abundance Genus Species;
run;

/* Keep this as our lookup table */
proc print data=wgs_top20 noobs;
    var Rank Microbe_Name Microbe_ID
        Mean_Abundance Genus Species;
    title "WGS With FF - Top 20 Microbe Lookup Table";
run;

title;

/* Select the Top 20 rows from the original abundance data */
proc sql;
    create table wgs_top20_abundance as
    select a.*
    from wgs_abundance as a
    inner join wgs_top20 as b
        on a.VAR1 = b.Microbe_ID;
quit;

/* Add M1-M20 names */
proc sql;
    create table wgs_top20_named as
    select a.*, b.Microbe_Name
    from wgs_top20_abundance as a
    left join wgs_top20 as b
        on a.VAR1 = b.Microbe_ID;
quit;

/* We no longer need the original VAR1 */
data wgs_top20_named;
    set wgs_top20_named;
    drop VAR1;
run;

/* Transpose:
   Before = one row per microbe
   After  = one row per sample
*/
proc transpose data=wgs_top20_named
               out=wgs_top20_wide(rename=(_NAME_=Run));
    id Microbe_Name;
    var _numeric_;
run;

proc contents data=wgs_top20_wide;
run;

proc print data=wgs_top20_wide(obs=10);
run;

/* Step 9: Create Final WGS Analysis Dataset WITH FF */

/*--------------------------------------------------------
  Step 9A: Sort both datasets by Run
--------------------------------------------------------*/

proc sort data=wgs_top20_wide;
    by Run;
run;

proc sort data=wgs_metadata;
    by Run;
run;

/*--------------------------------------------------------
  Step 9B: Merge metadata with Top 20 abundance
--------------------------------------------------------*/

data wgs_analysis_withFF;
    merge wgs_metadata(in=a)
          wgs_top20_wide(in=b);
    by Run;

    /* Keep samples that appear in both datasets */
    if a and b;
run;

/*--------------------------------------------------------
  Step 9C: Check structure of final dataset
--------------------------------------------------------*/

proc contents data=wgs_analysis_withFF;
run;

/*--------------------------------------------------------
  Step 9D: Check Tumor / Normal and Tissue Type
--------------------------------------------------------*/

proc freq data=wgs_analysis_withFF;

    tables Condition;

    tables 'Tissue.Type'n;

    tables 'Tissue.Type'n * Condition;

run;

/*--------------------------------------------------------
  Step 9E: Look at first 10 samples
--------------------------------------------------------*/

proc print data=wgs_analysis_withFF(obs=10) noobs;

    var Run
        Condition
        'Tissue.Type'n
        M1-M20;

run;

/* Step 10: Descriptive Analysis of Top 20 Microbes WGS - WITH FF */

/*--------------------------------------------------------
  Step 10A: Overall distribution of M1-M20
--------------------------------------------------------*/

proc means data=wgs_analysis_withFF
           n nmiss mean std median min max;
    var M1-M20;
    title "Distribution of Top 20 Microbes - WGS With FF";
run;

/*--------------------------------------------------------
  Step 10B: Compare abundance between Normal and Tumor
--------------------------------------------------------*/

proc sort data=wgs_analysis_withFF;
    by Condition;
run;

proc means data=wgs_analysis_withFF
           n mean std median min max;
    by Condition;
    var M1-M20;
    title "Top 20 Microbial Abundance by Tumor/Normal - WGS With FF";
run;

/*--------------------------------------------------------
  Step 10C: Check how many samples have ZERO abundance
--------------------------------------------------------*/

data wgs_zero_check;
    set wgs_analysis_withFF;

    array microbe M1-M20;
    array zero Z1-Z20;

    do i = 1 to 20;
        if microbe[i] = 0 then zero[i] = 1;
        else if not missing(microbe[i]) then zero[i] = 0;
    end;

    drop i;
run;

proc means data=wgs_zero_check
           n mean sum;
    var Z1-Z20;
    title "Zero Abundance Frequency for Top 20 Microbes - WGS With FF";
run;

/* STEP 11: Convert Relative Abundance to Percentage WGS With FF */

data wgs_analysis_withff_pct;
    set wgs_analysis_withff;

    M1_pct  = M1  * 100;
    M2_pct  = M2  * 100;
    M3_pct  = M3  * 100;
    M4_pct  = M4  * 100;
    M5_pct  = M5  * 100;
    M6_pct  = M6  * 100;
    M7_pct  = M7  * 100;
    M8_pct  = M8  * 100;
    M9_pct  = M9  * 100;
    M10_pct = M10 * 100;
    M11_pct = M11 * 100;
    M12_pct = M12 * 100;
    M13_pct = M13 * 100;
    M14_pct = M14 * 100;
    M15_pct = M15 * 100;
    M16_pct = M16 * 100;
    M17_pct = M17 * 100;
    M18_pct = M18 * 100;
    M19_pct = M19 * 100;
    M20_pct = M20 * 100;
run;

/* Check first 10 observations */

proc print data=wgs_analysis_withff_pct(obs=10) noobs;
    var Run Condition M1 M1_pct M2 M2_pct M3 M3_pct;
run;

/* STEP 12: Individual Logistic Regression Top 20 Microbes - WGS With FF Exposure unit = 1 percentage point */

%macro logistic_pct;

    %do i = 1 %to 20;

        title "WGS With FF - M&i Per 1 Percentage Point";

        proc logistic data=wgs_analysis_withff_pct;
            model Condition(event='Tumor') = M&i._pct;
        run;

    %end;

%mend;

%logistic_pct;

title;

/* STEP 13 - CORRECTED Individual Logistic Regression Summary WGS WITH FF */

ods exclude all;

%macro run_logistic;

    %do i = 1 %to 20;

        ods output
            ParameterEstimates = PE&i
            OddsRatios         = OR&i;

        proc logistic data=wgs_analysis_withFF_pct;
            model Condition(event='Tumor') = M&i._pct;
        run;

        data PE&i;
            length Microbe $3;
            set PE&i;

            where Variable = "M&i._pct";

            Microbe = "M&i";
            P_value = ProbChiSq;

            keep Microbe Estimate P_value;
        run;

        data OR&i;
            length Microbe $3;
            set OR&i;

            Microbe = "M&i";

            OR       = OddsRatioEst;
            Lower_CI = LowerCL;
            Upper_CI = UpperCL;

            keep Microbe OR Lower_CI Upper_CI;
        run;

    %end;

%mend;

%run_logistic;

ods exclude none;

/* Combine results */

data PE_all;
    length Microbe $3;
    set PE1-PE20;
run;

data OR_all;
    length Microbe $3;
    set OR1-OR20;
run;

proc sort data=PE_all;
    by Microbe;
run;

proc sort data=OR_all;
    by Microbe;
run;

data WGS_logistic_summary;
    merge PE_all OR_all;
    by Microbe;

    length Species $50;

    select (Microbe);

        when ("M1")  Species="Phocaeicola vulgatus";
        when ("M2")  Species="Bacteroides uniformis";
        when ("M3")  Species="Bacteroides fragilis";
        when ("M4")  Species="Escherichia coli";
        when ("M5")  Species="Phocaeicola dorei";
        when ("M6")  Species="Faecalibacterium prausnitzii";
        when ("M7")  Species="Blautia wexlerae";
        when ("M8")  Species="Prevotella copri";
        when ("M9")  Species="Cutibacterium acnes";
        when ("M10") Species="Roseburia intestinalis";
        when ("M11") Species="Anaerostipes hadrus";
        when ("M12") Species="Akkermansia muciniphila";
        when ("M13") Species="Dorea longicatena";
        when ("M14") Species="Bacteroides ovatus";
        when ("M15") Species="Parabacteroides distasonis";
        when ("M16") Species="Bacteroides thetaiotaomicron";
        when ("M17") Species="Alistipes onderdonkii";
        when ("M18") Species="Blautia obeum";
        when ("M19") Species="Parabacteroides merdae";
        when ("M20") Species="Bacteroides cellulosilyticus";

        otherwise Species="Unknown";

    end;
run;

/* Sort by P-value */

proc sort data=WGS_logistic_summary;
    by P_value;
run;

/* Print corrected table */

title "Top 20 WGS Microbes Associated with Tumor Status - WITH FF";

proc print data=WGS_logistic_summary noobs label;

    var Microbe Species OR Lower_CI Upper_CI P_value;

    format OR Lower_CI Upper_CI 8.3
           P_value pvalue6.4;

    label
        Microbe  = "Feature"
        Species  = "Species"
        OR       = "OR per 1% Increase"
        Lower_CI = "95% CI Lower"
        Upper_CI = "95% CI Upper"
        P_value  = "P-value";

run;

title;

/* STEP 14A: Create WGS Metadata WITHOUT FF */

data wgs_metadata_noFF;
    set wgs_metadata;

    if 'Tissue.Type'n ne "FF";
run;

/* Check */
proc freq data=wgs_metadata_noFF;
    tables Condition
           'Tissue.Type'n
           'Tissue.Type'n*Condition;
run;

proc contents data=wgs_metadata_noFF;
run;

/* STEP 14B Recalculate Top 5% Most Abundant Microbes WGS WITHOUT FF */

/*---------------------------------------------------------
 1. Create a list of the 756 NON-FF sample IDs
---------------------------------------------------------*/

proc sql noprint;

    select nliteral(strip(Run))
    into :nonff_samples separated by ' '
    from wgs_metadata_noFF;

quit;

/*---------------------------------------------------------
 2. Keep only Microbe ID + NON-FF sample columns
---------------------------------------------------------*/

data wgs_abundance_noFF;
    set wgs_abundance;

    keep VAR1 &nonff_samples;
run;

/* Check structure
   Expected:
   404 observations
   757 variables = VAR1 + 756 samples
---------------------------------------------------------*/

proc contents data=wgs_abundance_noFF;
run;

/*---------------------------------------------------------
 3. Calculate mean abundance across the 756 NON-FF samples
---------------------------------------------------------*/

data wgs_mean_noFF;
    set wgs_abundance_noFF;

    Mean_Abundance = mean(of _numeric_);

    Microbe_ID = VAR1;

    keep Microbe_ID Mean_Abundance;
run;

/*---------------------------------------------------------
 4. Add taxonomy information
---------------------------------------------------------*/

proc sql;

    create table wgs_ranked_noFF as

    select
        a.Microbe_ID,
        a.Mean_Abundance,
        b.Genus,
        b.Species

    from wgs_mean_noFF as a

    left join wgs_tax as b
        on a.Microbe_ID = b.VAR1

    order by a.Mean_Abundance desc;

quit;

/*---------------------------------------------------------
 5. Select Top 20
---------------------------------------------------------*/

data wgs_top20_noFF;
    set wgs_ranked_noFF(obs=20);

    Rank = _N_;

    keep Rank
         Microbe_ID
         Mean_Abundance
         Genus
         Species;
run;

/*---------------------------------------------------------
 6. Print final WITHOUT-FF Top 20
---------------------------------------------------------*/

title "Top 20 Most Abundant Microbes - WGS WITHOUT FF";

proc print data=wgs_top20_noFF noobs;

    var Rank
        Microbe_ID
        Mean_Abundance
        Genus
        Species;

    format Mean_Abundance 10.6;

run;

title;

/* STEP 15: Create WGS WITHOUT-FF Analysis Dataset New Top 20 microbes selected after removing FF */

/*---------------------------------------------------------
 15A. Give the new Top 20 microbes names N1-N20
---------------------------------------------------------*/

data wgs_top20_noFF_lookup;
    set wgs_top20_noFF;

    length Microbe_Name $3;
    Microbe_Name = cats("N", Rank);

    keep Rank Microbe_Name Microbe_ID
         Mean_Abundance Genus Species;
run;

/* Check lookup table */
proc print data=wgs_top20_noFF_lookup noobs;
    var Rank Microbe_Name Microbe_ID
        Mean_Abundance Genus Species;
    title "WGS WITHOUT FF - Top 20 Microbe Lookup";
run;

title;

/*---------------------------------------------------------
 15B. Select these 20 microbes from WITHOUT-FF abundance
---------------------------------------------------------*/

proc sql;
    create table wgs_top20_noFF_abundance as

    select a.*, b.Microbe_Name

    from wgs_abundance_noFF as a

    inner join wgs_top20_noFF_lookup as b
        on a.VAR1 = b.Microbe_ID;

quit;

/* Remove original microbe ID before transpose */
data wgs_top20_noFF_named;
    set wgs_top20_noFF_abundance;
    drop VAR1;
run;

/*---------------------------------------------------------
 15C. Transpose

 Before:
 one row = one microbe
 columns = 756 samples

 After:
 one row = one sample
 columns = N1-N20
---------------------------------------------------------*/

proc transpose data=wgs_top20_noFF_named
               out=wgs_top20_noFF_wide(rename=(_NAME_=Run));

    id Microbe_Name;
    var _numeric_;

run;

/* Check transpose */
proc contents data=wgs_top20_noFF_wide;
run;

proc print data=wgs_top20_noFF_wide(obs=5) noobs;
run;

/*---------------------------------------------------------
 15D. Merge with WITHOUT-FF metadata
---------------------------------------------------------*/

proc sort data=wgs_top20_noFF_wide;
    by Run;
run;

proc sort data=wgs_metadata_noFF;
    by Run;
run;

data wgs_analysis_noFF;

    merge wgs_metadata_noFF(in=a)
          wgs_top20_noFF_wide(in=b);

    by Run;

    if a and b;

run;

/*---------------------------------------------------------
 15E. Final QC
---------------------------------------------------------*/

proc contents data=wgs_analysis_noFF;
run;

proc freq data=wgs_analysis_noFF;

    tables Condition;
    tables 'Tissue.Type'n;
    tables 'Tissue.Type'n * Condition;

run;

proc print data=wgs_analysis_noFF(obs=10) noobs;

    var Run
        Condition
        'Tissue.Type'n
        N1-N20;

run;

title;

/* STEP 15F QC Find metadata samples missing from WGS abundance matrix */

proc sort data=wgs_metadata_noFF out=meta_check;
    by Run;
run;

proc sort data=wgs_top20_noFF_wide out=abund_check;
    by Run;
run;

data missing_from_abundance;
    merge meta_check(in=a)
          abund_check(in=b);
    by Run;

    if a and not b;
run;

title "NON-FF Metadata Samples Missing from WGS Abundance";

proc print data=missing_from_abundance noobs;
    var Run Condition Study 'Tissue.Type'n;
run;

proc freq data=missing_from_abundance;
    tables 'Tissue.Type'n*Condition / missing;
run;

title;

/* QC: Check ALL metadata against original WGS abundance */

proc sql noprint;

    select nliteral(strip(Run))
    into :all_wgs_samples separated by ' '
    from wgs_metadata;

quit;

/* Check which metadata Run IDs actually exist as
   columns in the ORIGINAL abundance dataset */

proc contents data=wgs_abundance
              out=abundance_vars(keep=name)
              noprint;
run;

proc sql;

    create table metadata_abundance_check as

    select
        a.Run,
        a.Condition,
        a.Study,
        a.'Tissue.Type'n,
        case
            when b.name is not null then "Matched"
            else "Missing"
        end as Status length=7

    from wgs_metadata as a

    left join abundance_vars as b
        on upcase(strip(a.Run)) = upcase(strip(b.name));

quit;

title "Original WGS Metadata vs Abundance Matrix";

proc freq data=metadata_abundance_check;
    tables Status;
    tables 'Tissue.Type'n*Status / missing;
run;

title;

/* STEP 16 CORRECT WGS WITH-FF ANALYTIC SAMPLE Expected: 887 total samples 167 FF 76 FFPE 644 Stool 0 Mucosa */

/*---------------------------------------------------------
 16A. Keep only metadata samples that actually have
      abundance data
---------------------------------------------------------*/

data wgs_metadata_withFF_correct;
    set metadata_abundance_check;

    if Status = "Matched";

    drop Status;
run;

/*---------------------------------------------------------
 16B. Check sample population
---------------------------------------------------------*/

title "Correct WGS WITH FF Analytic Population";

proc freq data=wgs_metadata_withFF_correct;

    tables Condition;
    tables 'Tissue.Type'n;
    tables 'Tissue.Type'n * Condition;

run;

title;

/*---------------------------------------------------------
 16C. Check number of observations
---------------------------------------------------------*/

proc contents data=wgs_metadata_withFF_correct;
run;

/* STEP 17 Rebuild CORRECT WGS WITH-FF Analysis Dataset Expected N = 887 */

proc sort data=wgs_metadata_withFF_correct;
    by Run;
run;

proc sort data=wgs_top20_wide;
    by Run;
run;

data wgs_analysis_withFF_correct;

    merge wgs_metadata_withFF_correct(in=a)
          wgs_top20_wide(in=b);

    by Run;

    if a and b;

run;

/* QC */
title "Correct WGS WITH FF Analysis Dataset";

proc contents data=wgs_analysis_withFF_correct;
run;

proc freq data=wgs_analysis_withFF_correct;
    tables Condition;
    tables 'Tissue.Type'n*Condition;
run;

proc print data=wgs_analysis_withFF_correct(obs=10) noobs;
    var Run Condition 'Tissue.Type'n M1-M20;
run;

title;

/* STEP 18A Convert abundance to percentage Correct WITH-FF dataset: N=887 */

data wgs_withFF_pct;
    set wgs_analysis_withFF_correct;

    array m{20} M1-M20;
    array mp{20} M1_pct M2_pct M3_pct M4_pct M5_pct M6_pct M7_pct M8_pct M9_pct M10_pct M11_pct M12_pct M13_pct M14_pct M15_pct M16_pct M17_pct M18_pct M19_pct M20_pct;

    do i = 1 to 20;
        mp{i} = m{i} * 100;
    end;

    drop i;
run;

/* STEP 18B Individual logistic regression */

%macro run_logistic;

    %do i = 1 %to 20;

        ods output ParameterEstimates=PE&i;

        proc logistic data=wgs_withFF_pct;
            model Condition(event='Tumor') = M&i._pct;
        run;

        ods output close;

        data PE&i;
            set PE&i;

            if Variable = "M&i._pct";

            Feature = "M&i.";

            OR = exp(Estimate);
            Lower95 = exp(Estimate - 1.96*StdErr);
            Upper95 = exp(Estimate + 1.96*StdErr);

            keep Feature OR Lower95 Upper95 ProbChiSq;
        run;

    %end;

    data wgs_withFF_logistic;
        set
        %do i = 1 %to 20;
            PE&i
        %end;
        ;
    run;

%mend;

%run_logistic;

/* STEP 18A - CORRECT VERSION Convert abundance from proportion to percentage */

data wgs_withFF_pct;
    set wgs_analysis_withFF_correct;

    M1_pct  = M1*100;
    M2_pct  = M2*100;
    M3_pct  = M3*100;
    M4_pct  = M4*100;
    M5_pct  = M5*100;
    M6_pct  = M6*100;
    M7_pct  = M7*100;
    M8_pct  = M8*100;
    M9_pct  = M9*100;
    M10_pct = M10*100;
    M11_pct = M11*100;
    M12_pct = M12*100;
    M13_pct = M13*100;
    M14_pct = M14*100;
    M15_pct = M15*100;
    M16_pct = M16*100;
    M17_pct = M17*100;
    M18_pct = M18*100;
    M19_pct = M19*100;
    M20_pct = M20*100;
run;

/* Quick check */
proc contents data=wgs_withFF_pct;
run;

/* STEP 18B Run 20 separate logistic regression models */

%macro run_logistic;

%do i = 1 %to 20;

    ods output ParameterEstimates=rawPE&i;

    proc logistic data=wgs_withFF_pct;
        model Condition(event='Tumor') = M&i._pct;
    run;

    ods output close;

    data PE&i;
        length Feature $4;
        set rawPE&i;

        if Variable = "M&i._pct";

        Feature = "M&i";

        OR      = exp(Estimate);
        Lower95 = exp(Estimate - 1.96*StdErr);
        Upper95 = exp(Estimate + 1.96*StdErr);
        Pvalue  = ProbChiSq;

        keep Feature OR Lower95 Upper95 Pvalue;
    run;

%end;

data wgs_withFF_logistic;
    set PE1-PE20;
run;

%mend;

%run_logistic;

/* Final result */
title "WGS WITH FF - Individual Logistic Regression Results";

proc print data=wgs_withFF_logistic noobs;
    var Feature OR Lower95 Upper95 Pvalue;

    format OR Lower95 Upper95 8.3
           Pvalue pvalue6.4;
run;

title;

/* STEP 19A WGS WITHOUT FF Convert abundance to percentage N = 720 */

data wgs_noFF_pct;
    set wgs_analysis_noFF;

    N1_pct  = N1*100;
    N2_pct  = N2*100;
    N3_pct  = N3*100;
    N4_pct  = N4*100;
    N5_pct  = N5*100;
    N6_pct  = N6*100;
    N7_pct  = N7*100;
    N8_pct  = N8*100;
    N9_pct  = N9*100;
    N10_pct = N10*100;
    N11_pct = N11*100;
    N12_pct = N12*100;
    N13_pct = N13*100;
    N14_pct = N14*100;
    N15_pct = N15*100;
    N16_pct = N16*100;
    N17_pct = N17*100;
    N18_pct = N18*100;
    N19_pct = N19*100;
    N20_pct = N20*100;
run;

/* QC */
proc freq data=wgs_noFF_pct;
    tables Condition;
run;

/* STEP 19B 20 separate logistic models WITHOUT FF */

%macro run_noFF_logistic;

%do i = 1 %to 20;

    ods output ParameterEstimates=rawNPE&i;

    proc logistic data=wgs_noFF_pct;
        model Condition(event='Tumor') = N&i._pct;
    run;

    ods output close;

    data NPE&i;
        length Feature $4;
        set rawNPE&i;

        if Variable = "N&i._pct";

        Feature = "N&i";

        OR      = exp(Estimate);
        Lower95 = exp(Estimate - 1.96*StdErr);
        Upper95 = exp(Estimate + 1.96*StdErr);
        Pvalue  = ProbChiSq;

        keep Feature OR Lower95 Upper95 Pvalue;
    run;

%end;

data wgs_noFF_logistic;
    set NPE1-NPE20;
run;

%mend;

%run_noFF_logistic;

/* FINAL TABLE */

title "WGS WITHOUT FF - Individual Logistic Regression Results";

proc print data=wgs_noFF_logistic noobs;
    var Feature OR Lower95 Upper95 Pvalue;

    format OR Lower95 Upper95 8.3
           Pvalue pvalue6.4;
run;

title;

/* STEP 20A WGS WITH FF - Combined Prediction Model Significant taxa from individual logistic models: M3 M4 M6 M7 M8 M9 M11 M15 M19 */

ods graphics on;

proc logistic data=wgs_withFF_pct plots(only)=roc;
    model Condition(event='Tumor') =
        M3_pct
        M4_pct
        M6_pct
        M7_pct
        M8_pct
        M9_pct
        M11_pct
        M15_pct
        M19_pct
        / clodds=wald;

    roc 'WGS With FF - Selected Top Taxa';
run;

ods graphics off;

/* STEP 20B WGS WITHOUT FF - Combined Prediction Model 7 significant taxa from individual logistic models */

ods graphics on;

proc logistic data=wgs_noFF_pct plots(only)=roc;
    model Condition(event='Tumor') =
        N2_pct
        N5_pct
        N6_pct
        N7_pct
        N8_pct
        N11_pct
        N15_pct
        / clodds=wald;
run;

ods graphics off;

/* STEP 21A WGS WITH FF Generate predicted probabilities */

proc logistic data=wgs_withFF_pct;
    model Condition(event='Tumor') =
        M3_pct
        M4_pct
        M6_pct
        M7_pct
        M8_pct
        M9_pct
        M11_pct
        M15_pct
        M19_pct;
        
    output out=pred_withFF
           pred=PredProb;
run;

/* Check predicted probabilities */

title "WGS WITH FF - Predicted Probabilities";

proc means data=pred_withFF
    n mean std min p25 median p75 max;
    var PredProb;
run;

proc print data=pred_withFF(obs=10) noobs;
    var Run Condition 'Tissue.Type'n PredProb;
run;

title;

/* STEP 22 WGS WITH FF Find optimal cutoff using Youden Index */

/* Create binary observed outcome */
data youden_withFF;
    set pred_withFF;

    if Condition = "Tumor" then Actual = 1;
    else if Condition = "Normal" then Actual = 0;
run;

/* Test cutoffs from 0.01 to 0.99 */
data cutoff_grid;
    do Cutoff = 0.01 to 0.99 by 0.01;
        output;
    end;
run;

/* Cross each observation with each cutoff */
proc sql;
    create table cutoff_test as
    select a.Actual,
           a.PredProb,
           b.Cutoff,
           (a.PredProb >= b.Cutoff) as Predicted
    from youden_withFF as a,
         cutoff_grid as b;
quit;

/* Calculate TP, TN, FP, FN for each cutoff */
proc sql;
    create table cutoff_stats as
    select Cutoff,

           sum(Actual=1 and Predicted=1) as TP,
           sum(Actual=0 and Predicted=0) as TN,
           sum(Actual=0 and Predicted=1) as FP,
           sum(Actual=1 and Predicted=0) as FN

    from cutoff_test
    group by Cutoff;
quit;

/* Calculate performance measures */
data cutoff_stats;
    set cutoff_stats;

    Sensitivity = TP / (TP + FN);
    Specificity = TN / (TN + FP);

    Youden = Sensitivity + Specificity - 1;

    Accuracy = (TP + TN) / (TP + TN + FP + FN);
    PPV = TP / (TP + FP);
    NPV = TN / (TN + FN);
run;

/* Find cutoff with maximum Youden Index */
proc sort data=cutoff_stats;
    by descending Youden;
run;

title "WGS WITH FF - Optimal Cutoff by Youden Index";

proc print data=cutoff_stats(obs=10) noobs;
    var Cutoff
        Sensitivity
        Specificity
        Youden
        Accuracy
        PPV
        NPV
        TP TN FP FN;

    format Sensitivity Specificity Youden
           Accuracy PPV NPV 8.4;
run;

title;

/* STEP 23 WGS WITHOUT FF Predicted probabilities + optimal Youden cutoff */

/* Generate predicted probabilities */
proc logistic data=wgs_noFF_pct;
    model Condition(event='Tumor') =
        N2_pct
        N5_pct
        N6_pct
        N7_pct
        N8_pct
        N11_pct
        N15_pct;

    output out=pred_noFF
           pred=PredProb;
run;

/* Create binary observed outcome */
data youden_noFF;
    set pred_noFF;

    if Condition = "Tumor" then Actual = 1;
    else if Condition = "Normal" then Actual = 0;
run;

/* Test cutoffs from 0.01 to 0.99 */
data cutoff_grid_noFF;
    do Cutoff = 0.01 to 0.99 by 0.01;
        output;
    end;
run;

/* Apply every cutoff */
proc sql;
    create table cutoff_test_noFF as
    select a.Actual,
           a.PredProb,
           b.Cutoff,
           (a.PredProb >= b.Cutoff) as Predicted
    from youden_noFF as a,
         cutoff_grid_noFF as b;
quit;

/* TP, TN, FP, FN */
proc sql;
    create table cutoff_stats_noFF as
    select Cutoff,

           sum(Actual=1 and Predicted=1) as TP,
           sum(Actual=0 and Predicted=0) as TN,
           sum(Actual=0 and Predicted=1) as FP,
           sum(Actual=1 and Predicted=0) as FN

    from cutoff_test_noFF
    group by Cutoff;
quit;

/* Performance measures */
data cutoff_stats_noFF;
    set cutoff_stats_noFF;

    Sensitivity = TP / (TP + FN);
    Specificity = TN / (TN + FP);

    Youden = Sensitivity + Specificity - 1;

    Accuracy = (TP + TN) /
               (TP + TN + FP + FN);

    PPV = TP / (TP + FP);
    NPV = TN / (TN + FN);
run;

/* Highest Youden first */
proc sort data=cutoff_stats_noFF;
    by descending Youden;
run;

title "WGS WITHOUT FF - Optimal Cutoff by Youden Index";

proc print data=cutoff_stats_noFF(obs=10) noobs;
    var Cutoff
        Sensitivity
        Specificity
        Youden
        Accuracy
        PPV
        NPV
        TP TN FP FN;

    format Sensitivity Specificity Youden
           Accuracy PPV NPV 8.4;
run;

title;

/* STEP 24A WGS WITH FF 4-Fold Cross-Validation x 10 Repetitions Fixed 9-Taxa Model */

data cv_pred_withFF;
    length Run $11 Condition $6;
    length Rep FoldNum PredProb 8;
    stop;
run;

/* Macro for 10 repetitions */
%macro cv_withFF;

%do rep = 1 %to 10;

    /*-----------------------------------------------
      Randomly assign observations to 4 folds
    ------------------------------------------------*/
    data cv_temp;
        set wgs_withFF_pct;
        Random = rand("uniform");
    run;

    proc sort data=cv_temp;
        by Condition Random;
    run;

    data cv_temp;
        set cv_temp;
        by Condition;

        if first.Condition then Count = 0;
        Count + 1;

        Fold = mod(Count-1,4) + 1;
    run;

    /*-----------------------------------------------
      Run each fold
    ------------------------------------------------*/
    %do fold = 1 %to 4;

        data train test;
            set cv_temp;

            if Fold = &fold then output test;
            else output train;
        run;

        /* Fit model using training data */
        proc logistic data=train noprint
            outmodel=cv_model;

            model Condition(event='Tumor') =
                M3_pct
                M4_pct
                M6_pct
                M7_pct
                M8_pct
                M9_pct
                M11_pct
                M15_pct
                M19_pct;
        run;

        /* Apply model to held-out test data */
        proc logistic inmodel=cv_model noprint;
            score data=test
                  out=test_scored;
        run;

        /* Keep predicted Tumor probability */
        data test_scored2;
            set test_scored;

            length Rep FoldNum 8;

            Rep     = &rep;
            FoldNum = &fold;

            /*
              PROC LOGISTIC SCORE should create
              P_Tumor = predicted probability of Tumor
            */

            PredProb = P_Tumor;

            keep Run Condition Rep FoldNum PredProb;
        run;

        /* Add held-out predictions */
        proc append base=cv_pred_withFF
                    data=test_scored2 force;
        run;

    %end;

%end;

%mend;

/* Run cross-validation */
%cv_withFF;

/* Check CV dataset */

title "WGS WITH FF - Cross-Validated Predictions";

proc contents data=cv_pred_withFF;
run;

proc means data=cv_pred_withFF
    n nmiss mean std min median max;

    var PredProb;
run;

proc freq data=cv_pred_withFF;
    tables Rep*Condition / norow nocol nopercent;
run;

title;

/* STEP 24B WGS WITH FF Calculate Cross-Validated AUC for Each Repetition */

/* Create binary outcome */
data cv_auc_withFF;
    set cv_pred_withFF;

    if Condition = "Tumor" then Y = 1;
    else if Condition = "Normal" then Y = 0;
run;

/* Calculate AUC separately for each of the 10 repetitions */
proc sort data=cv_auc_withFF;
    by Rep;
run;

ods output Association=auc_by_rep_withFF;

proc logistic data=cv_auc_withFF;
    by Rep;
    model Y(event='1') = PredProb;
run;

ods output close;

/* Look at AUC results */
proc print data=auc_by_rep_withFF;
    title "WGS WITH FF - Cross-Validated AUC by Repetition";
run;

/* STEP 24C WGS WITH FF Extract AUC and Summarize Across 10 Repetitions */

/* Extract c-statistic (= AUC) from each repetition */
data auc_clean_withFF;
    set auc_by_rep_withFF;

    if Label2 = "c" then do;
        AUC = nValue2;
        output;
    end;

    keep Rep AUC;
run;

/* Print the 10 AUC values */
proc print data=auc_clean_withFF noobs;
    title "WGS WITH FF - Cross-Validated AUC by Repetition";
run;

/* Mean, SD, Min, Max */
proc means data=auc_clean_withFF mean std min max maxdec=4;
    var AUC;
    title "WGS WITH FF - Summary of Cross-Validated AUC";
run;

/* STEP 25A WGS WITHOUT FF 4-Fold Cross-Validation x 10 Repetitions Fixed 7-Taxa Model */

/* Create empty dataset to store predictions */
data cv_pred_noFF;
    length Run $11 Condition $6;
    length Rep FoldNum PredProb 8;
    stop;
run;

/* Macro for 10 repetitions */
%macro cv_noFF;

%do rep = 1 %to 10;

    /*-----------------------------------------------
      Randomly assign observations to 4 folds
    ------------------------------------------------*/
    data cv_temp_noFF;
        set wgs_noFF_pct;
        Random = rand("uniform");
    run;

    proc sort data=cv_temp_noFF;
        by Condition Random;
    run;

    data cv_temp_noFF;
        set cv_temp_noFF;
        by Condition;

        if first.Condition then Count = 0;
        Count + 1;

        Fold = mod(Count-1,4) + 1;
    run;

    /*-----------------------------------------------
      Run each fold
    ------------------------------------------------*/
    %do fold = 1 %to 4;

        data train_noFF test_noFF;
            set cv_temp_noFF;

            if Fold = &fold then output test_noFF;
            else output train_noFF;
        run;

        /* Fit model using training data */
        proc logistic data=train_noFF noprint
            outmodel=cv_model_noFF;

            model Condition(event='Tumor') =
                N2_pct
                N5_pct
                N6_pct
                N7_pct
                N8_pct
                N11_pct
                N15_pct;
        run;

        /* Apply model to held-out test data */
        proc logistic inmodel=cv_model_noFF noprint;
            score data=test_noFF
                  out=test_scored_noFF;
        run;

        /* Keep predicted Tumor probability */
        data test_scored2_noFF;
            set test_scored_noFF;

            length Rep FoldNum 8;

            Rep     = &rep;
            FoldNum = &fold;

            PredProb = P_Tumor;

            keep Run Condition Rep FoldNum PredProb;
        run;

        /* Add held-out predictions */
        proc append base=cv_pred_noFF
                    data=test_scored2_noFF force;
        run;

    %end;

%end;

%mend;

/* Run cross-validation */
%cv_noFF;

/* Check CV dataset */

title "WGS WITHOUT FF - Cross-Validated Predictions";

proc contents data=cv_pred_noFF;
run;

proc means data=cv_pred_noFF
    n nmiss mean std min median max;
    var PredProb;
run;

proc freq data=cv_pred_noFF;
    tables Rep*Condition / norow nocol nopercent;
run;

title;

/* STEP 25B + 25C WGS WITHOUT FF Cross-Validated AUC for 10 Repetitions + Summary */

/* Create binary outcome */
data cv_auc_noFF;
    set cv_pred_noFF;

    if Condition = "Tumor" then Y = 1;
    else if Condition = "Normal" then Y = 0;
run;

/* Sort by repetition */
proc sort data=cv_auc_noFF;
    by Rep;
run;

/* Calculate AUC separately for each repetition */
ods output Association=auc_by_rep_noFF;

proc logistic data=cv_auc_noFF;
    by Rep;
    model Y(event='1') = PredProb;
run;

ods output close;

/* Extract c-statistic = AUC */
data auc_clean_noFF;
    set auc_by_rep_noFF;

    if Label2 = "c" then do;
        AUC = nValue2;
        output;
    end;

    keep Rep AUC;
run;

/* Print all 10 CV AUCs */
title "WGS WITHOUT FF - Cross-Validated AUC by Repetition";

proc print data=auc_clean_noFF noobs;
run;

/* Summarize the 10 repetitions */
title "WGS WITHOUT FF - Summary of Cross-Validated AUC";

proc means data=auc_clean_noFF mean std min max maxdec=4;
    var AUC;
run;

title;

/* STEP 26 WGS AUC with 95% CI WITH FF and WITHOUT FF */

/*---------------------------------------------------------
 1. WGS WITH FF
---------------------------------------------------------*/

title "WGS WITH FF - ROC AUC with 95% CI";

proc logistic data=wgs_withFF_pct plots(only)=roc;
    model Condition(event='Tumor') =
        M3_pct
        M4_pct
        M6_pct
        M7_pct
        M8_pct
        M9_pct
        M11_pct
        M15_pct
        M19_pct
        / outroc=roc_withFF;

    roccontrast;
run;

title;

/*---------------------------------------------------------
 2. WGS WITHOUT FF
---------------------------------------------------------*/

title "WGS WITHOUT FF - ROC AUC with 95% CI";

proc logistic data=wgs_noFF_pct plots(only)=roc;
    model Condition(event='Tumor') =
        N2_pct
        N5_pct
        N6_pct
        N7_pct
        N8_pct
        N11_pct
        N15_pct
        / outroc=roc_noFF;

    roccontrast;
run;

title;

title;
footnote;
ods output close;
ods exclude none;

/* RNA-seq analysis */

/* RNA Microbiome Analysis Step 1: Import RNA Metadata */

proc import datafile="&path./metadata_from_rna_complete_ps.csv"
    out=rna_metadata
    dbms=csv
    replace;
    guessingrows=max;
run;

/* Check dataset structure */
proc contents data=rna_metadata;
run;

/* Check sample distribution */
proc freq data=rna_metadata;
    tables Condition;
    tables 'Tissue.Type'n;
    tables 'Tissue.Type'n * Condition / missing;
run;

/* Step 2: Import RNA Relative Abundance Data */

proc import
    datafile="&path./otu_relative_abundance_from_rna_complete_ps.csv"
    out=rna_abundance
    dbms=csv
    replace;
    guessingrows=max;
run;

/* Check abundance dataset structure */
proc contents data=rna_abundance;
run;

/* View first 10 observations */
proc print data=rna_abundance(obs=10);
run;

/* Step 3: Check RNA Sample Matching Corrected Version */

/* Extract sample IDs directly from abundance variable names */
proc contents data=rna_abundance
    out=rna_vars(keep=name varnum)
    noprint;
run;

data rna_sample_ids;
    length Run $32;
    set rna_vars;

    if upcase(strip(name)) ne "VAR1" then do;
        Run = strip(name);
        output;
    end;

    keep Run;
run;

/* Check extracted IDs */
proc print data=rna_sample_ids(obs=20) noobs;
run;

/* Match with metadata */
proc sql;

    create table rna_match_check as
    select
        a.*,
        case
            when b.Run ne "" then 1
            else 0
        end as Matched
    from rna_metadata as a
    left join rna_sample_ids as b
        on strip(upcase(a.Run)) = strip(upcase(b.Run));

quit;

/* Check matching */
proc freq data=rna_match_check;
    tables Matched;
run;

/* Print only unmatched samples */
proc print data=rna_match_check noobs;
    where Matched = 0;
run;

/* Step 4: Import RNA Taxonomy Table */

proc import
    datafile="&path./tax_table_from_rna_complete_ps.csv"
    out=rna_taxonomy
    dbms=csv
    replace;
    guessingrows=max;
run;

/* Check structure */
proc contents data=rna_taxonomy;
run;

/* View first 20 taxa */
proc print data=rna_taxonomy(obs=20);
run;

/* STEP 5 Identify Top 5% Most Abundant Taxa - RNA Ranking criterion: Mean relative abundance across all 468 RNA samples Top 5%: CEIL(total number of taxa * 0.05) */

/*--------------------------------------------------------
  5A. Calculate mean abundance for each taxon
--------------------------------------------------------*/

data rna_mean_abundance;
    set rna_abundance;

    /* All numeric variables are sample abundance columns */
    array samples _numeric_;

    Mean_Abundance = mean(of samples[*]);

    keep VAR1 Mean_Abundance;
run;

/*--------------------------------------------------------
  5B. Merge abundance with taxonomy
--------------------------------------------------------*/

proc sort data=rna_mean_abundance;
    by VAR1;
run;

proc sort data=rna_taxonomy;
    by VAR1;
run;

data rna_ranked_tax;
    merge rna_mean_abundance(in=a)
          rna_taxonomy(in=b);
    by VAR1;

    if a and b;

    /* Keep taxa with identified species */
    if not missing(Species);
run;

/*--------------------------------------------------------
  5C. Rank by mean relative abundance
--------------------------------------------------------*/

proc sort data=rna_ranked_tax;
    by descending Mean_Abundance;
run;

/* Assign abundance rank */
data rna_ranked_tax;
    set rna_ranked_tax;

    Rank = _N_;
run;

/*--------------------------------------------------------
  5D. Determine number corresponding to Top 5%
--------------------------------------------------------*/

proc sql noprint;

    select count(*)
    into :N_taxa trimmed
    from rna_ranked_tax;

quit;

/* Round UP to include at least 5% */
%let N_top5 = %sysfunc(ceil(%sysevalf(&N_taxa * 0.05)));

%put NOTE: Total eligible RNA taxa = &N_taxa;
%put NOTE: Number of taxa in Top 5 Percent = &N_top5;

/*--------------------------------------------------------
  5E. Save Top 5% most abundant taxa
--------------------------------------------------------*/

data rna_top5pct;
    set rna_ranked_tax(obs=&N_top5);

    Taxon_Name = cats("M", Rank);
run;

/*--------------------------------------------------------
  5F. Print Top 5%
--------------------------------------------------------*/

title "Top 5% Most Abundant Taxa - RNA";

proc print data=rna_top5pct noobs;

    var Rank
        VAR1
        Mean_Abundance
        Genus
        Species;

    format Mean_Abundance 10.6;

    label
        Rank           = "Rank"
        VAR1           = "Taxon ID"
        Mean_Abundance = "Mean Relative Abundance"
        Genus          = "Genus"
        Species        = "Species";

run;

title;

/*--------------------------------------------------------
  5G. QC
--------------------------------------------------------*/

proc sql;

    select
        count(*) as Number_Top5_Taxa,
        min(Mean_Abundance) as Lowest_Abundance_In_Top5 format=10.6,
        max(Mean_Abundance) as Highest_Abundance_In_Top5 format=10.6

    from rna_top5pct;

quit;

/* STEP 6 Create Sample-Level RNA Analysis Dataset Using Top 5% Most Abundant Taxa Input: rna_top5pct rna_abundance rna_metadata Expected final dataset: 468 samples M1-M38 = Top 5% taxa Tumor: 1=Tumor, 0=Normal Abundance converted: proportion -> percentage points */

/*--------------------------------------------------------
  STEP 6A
  Create Top 5% Taxon Mapping

  M1 = most abundant taxon
  M2 = second most abundant taxon
  ...
--------------------------------------------------------*/

data rna_top5_map;
    set rna_top5pct;

    length Microbe $8;

    Microbe = cats("M", Rank);

    keep
        VAR1
        Rank
        Microbe
        Genus
        Species
        Mean_Abundance;
run;

/* Display mapping */
title "RNA Top 5% Taxon Mapping";

proc print data=rna_top5_map noobs;

    var
        Rank
        Microbe
        VAR1
        Species
        Mean_Abundance;

    format Mean_Abundance 10.6;

run;

title;

/*--------------------------------------------------------
  STEP 6B
  Add Microbe ID (M1-M38) to abundance matrix

  IMPORTANT:
  Do NOT bring Rank into this dataset.
  Otherwise PROC TRANSPOSE will treat Rank as a sample.
--------------------------------------------------------*/

proc sql;

    create table rna_top5_abundance as

    select
        a.*,
        b.Microbe

    from rna_abundance as a

    inner join rna_top5_map as b

        on strip(a.VAR1) = strip(b.VAR1)

    order by b.Rank;

quit;

/*--------------------------------------------------------
  STEP 6C
  QC before transpose

  Expected:
      38 observations
      VAR1
      468 sample variables
      Microbe

  There should NOT be a numeric Rank variable.
--------------------------------------------------------*/

proc contents data=rna_top5_abundance;
run;

/*--------------------------------------------------------
  STEP 6D
  Transpose Taxa x Samples
  into Samples x Taxa

  Before:
      38 rows = taxa
      468 sample abundance columns

  After:
      468 rows = samples
      M1-M38 = taxa
--------------------------------------------------------*/

proc transpose
    data=rna_top5_abundance
    out=rna_top5_wide(drop=_LABEL_);

    id Microbe;

    /*
       Only numeric variables remaining here
       should be the 468 abundance sample columns.
    */
    var _numeric_;

run;

/*--------------------------------------------------------
  STEP 6E
  Convert _NAME_ into Run ID
--------------------------------------------------------*/

data rna_top5_wide;
    set rna_top5_wide;

    length Run $32;

    Run = strip(_NAME_);

    drop _NAME_;
run;

/*--------------------------------------------------------
  STEP 6F
  QC immediately after transpose

  THIS MUST BE 468 observations.
--------------------------------------------------------*/

title "QC - RNA Transposed Top 5% Dataset";

proc contents data=rna_top5_wide;
run;

proc print data=rna_top5_wide(obs=5) noobs;

    var Run M1-M5;

run;

title;

/* STEP 6G - Merge with metadata */

proc sql;

    create table rna_analysis_top5 as

    select
        a.Run,
        b.Condition,
        b.Study,
        b.'Tissue.Type'n,

        a.M1,  a.M2,  a.M3,  a.M4,  a.M5,
        a.M6,  a.M7,  a.M8,  a.M9,  a.M10,
        a.M11, a.M12, a.M13, a.M14, a.M15,
        a.M16, a.M17, a.M18, a.M19, a.M20,
        a.M21, a.M22, a.M23, a.M24, a.M25,
        a.M26, a.M27, a.M28, a.M29, a.M30,
        a.M31, a.M32, a.M33, a.M34, a.M35,
        a.M36, a.M37, a.M38

    from rna_top5_wide as a

    inner join rna_metadata as b

        on strip(upcase(a.Run))
         = strip(upcase(b.Run));

quit;

/* STEP 6H - Create Tumor outcome and convert abundance to percentage points */

data rna_analysis_top5;
    set rna_analysis_top5;

    if strip(upcase(Condition)) = "TUMOR" then Tumor = 1;
    else if strip(upcase(Condition)) = "NORMAL" then Tumor = 0;
    else Tumor = .;

    array microbes[38]
        M1-M38;

    do i = 1 to 38;
        microbes[i] = microbes[i] * 100;
    end;

    drop i;

run;

/* STEP 6I - FINAL QC */

title "RNA Top 5% Final Sample Size QC";

proc sql;

    select
        count(*) as N_Total,
        sum(Tumor=1) as N_Tumor,
        sum(Tumor=0) as N_Normal,
        sum(missing(Tumor)) as N_Missing_Outcome

    from rna_analysis_top5;

quit;

title;

/* STEP 6J - Check outcome / tissue */

proc freq data=rna_analysis_top5;

    tables Condition Tumor 'Tissue.Type'n / missing;

run;

/* STEP 6K - Check final structure */

proc contents data=rna_analysis_top5;
run;

/* STEP 6L - Check actual abundance values */

title "RNA Top 5% Analysis Dataset - First 10 Samples";

proc print data=rna_analysis_top5(obs=10) noobs;

    var
        Run
        Condition
        'Tissue.Type'n
        Tumor
        M1-M10;

run;

title;

/* STEP 7 RNA Prediction Model Selection Goal: Predict Tumor vs Normal Candidate predictors: Top 5% most abundant RNA taxa M1-M38 Outcome: Tumor = 1 Normal = 0 Selection: Stepwise logistic regression AIC-based model selection */

/*--------------------------------------------------------
  STEP 7A
  Fit full model with all 38 candidate taxa

  Purpose:
      Establish full candidate model
      and obtain model fit statistics
--------------------------------------------------------*/

ods output
    FitStatistics = RNA_Full_Fit
    Association   = RNA_Full_Association;

title "RNA Full Prediction Model - 38 Candidate Taxa";

proc logistic data=rna_analysis_top5;

    model Tumor(event='1') =
        M1 M2 M3 M4 M5 M6 M7 M8 M9 M10
        M11 M12 M13 M14 M15 M16 M17 M18 M19 M20
        M21 M22 M23 M24 M25 M26 M27 M28 M29 M30
        M31 M32 M33 M34 M35 M36 M37 M38;

run;

title;

/*--------------------------------------------------------
  STEP 7B
  Stepwise Model Selection

  All 38 taxa are candidate predictors.

  SLENTRY = 0.20
  SLSTAY  = 0.20

  We use a relatively liberal threshold here because
  the goal is prediction, not significance testing.

  INCLUDE=0 means no taxon is forced into the model.
--------------------------------------------------------*/

ods output
    ParameterEstimates = RNA_Stepwise_PE
    FitStatistics      = RNA_Stepwise_Fit
    Association        = RNA_Stepwise_Association;

title "RNA Stepwise Prediction Model - Top 5% Candidate Taxa";

proc logistic data=rna_analysis_top5;

    model Tumor(event='1') =
        M1 M2 M3 M4 M5 M6 M7 M8 M9 M10
        M11 M12 M13 M14 M15 M16 M17 M18 M19 M20
        M21 M22 M23 M24 M25 M26 M27 M28 M29 M30
        M31 M32 M33 M34 M35 M36 M37 M38

        / selection=stepwise
          slentry=0.20
          slstay=0.20
          details
          lackfit;

run;

title;

/*--------------------------------------------------------
  STEP 7C
  Print selected predictors
--------------------------------------------------------*/

title "Selected RNA Taxa - Stepwise Prediction Model";

proc print data=RNA_Stepwise_PE noobs;

    var
        Variable
        Estimate
        StdErr
        WaldChiSq
        ProbChiSq;

run;

title;

/*--------------------------------------------------------
  STEP 7D
  Model Fit
--------------------------------------------------------*/

title "RNA Stepwise Model Fit Statistics";

proc print data=RNA_Stepwise_Fit noobs;
run;

title;

/*--------------------------------------------------------
  STEP 7E
  Model Discrimination
--------------------------------------------------------*/

title "RNA Stepwise Model Discrimination";

proc print data=RNA_Stepwise_Association noobs;
run;

title;

/* STEP 8 Final RNA Prediction Model Selected from Top 5% candidate pool: 13 taxa Outcome: Tumor = 1 Normal = 0 */

/*--------------------------------------------------------
  8A. Fit final 13-taxa model
--------------------------------------------------------*/

ods output
    ParameterEstimates = RNA_Final_PE
    CLoddsWald         = RNA_Final_OR
    FitStatistics      = RNA_Final_Fit
    Association        = RNA_Final_Association;

title "Final RNA 13-Taxa Prediction Model";

proc logistic data=rna_analysis_top5
              plots(only)=roc;

    model Tumor(event='1') =

        M2
        M3
        M5
        M11
        M12
        M13
        M15
        M18
        M22
        M24
        M30
        M34
        M37

        / clodds=wald;

    output out=RNA_Final_Pred
           pred=Pred_Prob;

run;

title;

/*--------------------------------------------------------
  8B. Parameter estimates
--------------------------------------------------------*/

title "Final RNA Prediction Model - Parameter Estimates";

proc print data=RNA_Final_PE noobs;

    var
        Variable
        Estimate
        StdErr
        WaldChiSq
        ProbChiSq;

run;

title;

/*--------------------------------------------------------
  8C. Odds ratios
--------------------------------------------------------*/

title "Final RNA Prediction Model - Odds Ratios";

proc print data=RNA_Final_OR noobs;
run;

title;

/*--------------------------------------------------------
  8D. Model fit
--------------------------------------------------------*/

title "Final RNA Prediction Model - Fit Statistics";

proc print data=RNA_Final_Fit noobs;
run;

title;

/*--------------------------------------------------------
  8E. Apparent discrimination / AUC
--------------------------------------------------------*/

title "Final RNA Prediction Model - Discrimination";

proc print data=RNA_Final_Association noobs;
run;

title;

/*--------------------------------------------------------
  8F. Check predicted probabilities
--------------------------------------------------------*/

title "RNA Final Model - Predicted Probabilities";

proc print data=RNA_Final_Pred(obs=20) noobs;

    var
        Run
        Condition
        Tumor
        Pred_Prob;

run;

title;

/* STEP 9 Repeated 4-Fold Cross-Validation Final RNA 13-Taxa Prediction Model Predictors: M2 M3 M5 M11 M12 M13 M15 M18 M22 M24 M30 M34 M37 Outcome: Tumor = 1 Normal = 0 Validation: 4-fold cross-validation 10 repetitions Total = 40 validation folds */

/*--------------------------------------------------------
  9A. Sort data for stratified sampling
--------------------------------------------------------*/

proc sort data=rna_analysis_top5
          out=RNA_CV_Base;
    by Tumor;
run;

/* Check sample size */

proc freq data=RNA_CV_Base;
    tables Tumor;
    title "RNA Dataset Used for Cross-Validation";
run;

/*--------------------------------------------------------
  9B. Create empty dataset for all CV predictions
--------------------------------------------------------*/

data RNA_CV_AllPred;
    length Rep Fold Tumor Pred_Prob 8;
    stop;
run;

/*--------------------------------------------------------
  9C. Repeated 4-Fold Cross-Validation Macro
--------------------------------------------------------*/

%macro RNA_CV;

    %do rep = 1 %to 10;

        /*------------------------------------------------
          Randomly divide data into 4 folds

          STRATA Tumor keeps approximately the same
          Tumor/Normal proportion in each fold.
        ------------------------------------------------*/

        proc surveyselect
            data=RNA_CV_Base
            out=RNA_CV_Split
            groups=4
            seed=%eval(20260810 + &rep)
            noprint;

            strata Tumor;

        run;

        /*------------------------------------------------
          Loop through the four validation folds
        ------------------------------------------------*/

        %do fold = 1 %to 4;

            /*--------------------------------------------
              Training data = other 3 folds
            --------------------------------------------*/

            data RNA_Train;
                set RNA_CV_Split;

                if GroupID ne &fold;

            run;

            /*--------------------------------------------
              Validation data = current fold
            --------------------------------------------*/

            data RNA_Test;
                set RNA_CV_Split;

                if GroupID = &fold;

            run;

            /*--------------------------------------------
              Fit 13-taxa logistic model
              using TRAINING DATA ONLY
            --------------------------------------------*/

            proc logistic
                data=RNA_Train
                outmodel=RNA_Model
                noprint;

                model Tumor(event='1') =

                    M2
                    M3
                    M5
                    M11
                    M12
                    M13
                    M15
                    M18
                    M22
                    M24
                    M30
                    M34
                    M37;

            run;

            /*--------------------------------------------
              Apply training model to validation data
            --------------------------------------------*/

            proc logistic
                inmodel=RNA_Model
                noprint;

                score
                    data=RNA_Test
                    out=RNA_Test_Pred;

            run;

            /*--------------------------------------------
              Keep predicted probability for Tumor = 1
            --------------------------------------------*/

            data RNA_Test_Pred2;

                set RNA_Test_Pred;

                Rep  = &rep;
                Fold = &fold;

                Pred_Prob = P_1;

                keep
                    Rep
                    Fold
                    Tumor
                    Pred_Prob;

            run;

            /*--------------------------------------------
              Add predictions to master dataset
            --------------------------------------------*/

            proc append
                base=RNA_CV_AllPred
                data=RNA_Test_Pred2
                force;

            run;

        %end;

    %end;

%mend;

/*--------------------------------------------------------
  9D. Run repeated CV
--------------------------------------------------------*/

%RNA_CV;

/* STEP 10 QC Cross-Validation Predictions */

/* Expected:
   468 samples × 10 repetitions = 4680 predictions
*/

proc sql;

    select
        count(*) as Total_Predictions,
        count(distinct Rep) as Number_Repetitions

    from RNA_CV_AllPred;

quit;

proc freq data=RNA_CV_AllPred;

    tables Rep*Fold / norow nocol nopercent;

    title "Number of Validation Samples by Rep and Fold";

run;

/* Check probability distribution */

proc means data=RNA_CV_AllPred
    n mean std min p25 median p75 max;

    var Pred_Prob;

    title "Distribution of Cross-Validated Predicted Probabilities";

run;

/* STEP 11 Overall Cross-Validated ROC / AUC */

ods output
    Association=RNA_CV_Association;

proc logistic data=RNA_CV_AllPred;

    model Tumor(event='1') = Pred_Prob;

    /* The default ROC and association table use the fitted score. */

    title "RNA Repeated 4-Fold Cross-Validated ROC";

run;

/* Display AUC */

proc print data=RNA_CV_Association noobs;

    title "RNA Cross-Validated AUC";

run;

/* STEP 12 Classification Performance at Threshold = 0.50 */

data RNA_CV_Class;

    set RNA_CV_AllPred;

    if Pred_Prob >= 0.50 then Pred_Tumor = 1;
    else Pred_Tumor = 0;

run;

/* Confusion matrix */

proc freq data=RNA_CV_Class;

    tables Tumor*Pred_Tumor /
        norow
        nocol
        nopercent;

    title "RNA Cross-Validated Confusion Matrix - Cutoff 0.50";

run;

/* STEP 13 Calculate Sensitivity, Specificity, Accuracy, PPV and NPV */

proc sql;

    create table RNA_CV_Performance as

    select

        sum(case
                when Tumor=1 and Pred_Tumor=1
                then 1 else 0
            end) as TP,

        sum(case
                when Tumor=0 and Pred_Tumor=0
                then 1 else 0
            end) as TN,

        sum(case
                when Tumor=0 and Pred_Tumor=1
                then 1 else 0
            end) as FP,

        sum(case
                when Tumor=1 and Pred_Tumor=0
                then 1 else 0
            end) as FN

    from RNA_CV_Class;

quit;

data RNA_CV_Performance;

    set RNA_CV_Performance;

    Sensitivity =
        TP / (TP + FN);

    Specificity =
        TN / (TN + FP);

    Accuracy =
        (TP + TN) /
        (TP + TN + FP + FN);

    PPV =
        TP / (TP + FP);

    NPV =
        TN / (TN + FN);

    format
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        percent8.2;

run;

proc print data=RNA_CV_Performance noobs;

    var
        TP
        TN
        FP
        FN
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV;

    title
        "RNA Cross-Validated Prediction Performance - Cutoff 0.50";

run;

/* STEP 14 Performance for Each Repetition This checks stability of the model across different random CV splits. */

proc sort data=RNA_CV_Class;
    by Rep;
run;

proc sql;

    create table RNA_CV_Performance_ByRep as

    select

        Rep,

        sum(case
                when Tumor=1 and Pred_Tumor=1
                then 1 else 0
            end) as TP,

        sum(case
                when Tumor=0 and Pred_Tumor=0
                then 1 else 0
            end) as TN,

        sum(case
                when Tumor=0 and Pred_Tumor=1
                then 1 else 0
            end) as FP,

        sum(case
                when Tumor=1 and Pred_Tumor=0
                then 1 else 0
            end) as FN

    from RNA_CV_Class

    group by Rep;

quit;

data RNA_CV_Performance_ByRep;

    set RNA_CV_Performance_ByRep;

    Sensitivity =
        TP / (TP + FN);

    Specificity =
        TN / (TN + FP);

    Accuracy =
        (TP + TN) /
        (TP + TN + FP + FN);

    PPV =
        TP / (TP + FP);

    NPV =
        TN / (TN + FN);

run;

proc print data=RNA_CV_Performance_ByRep noobs;

    format
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        percent8.2;

    title
        "RNA Prediction Performance by Cross-Validation Repetition";

run;

/* STEP 15 Mean and SD of Prediction Performance */

proc means data=RNA_CV_Performance_ByRep
    n mean std min max;

    var
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV;

    title
        "Mean Cross-Validated RNA Prediction Performance";

run;

/* STEP 16 Final Summary Dataset */

proc means data=RNA_CV_Performance_ByRep
    noprint;

    var
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV;

    output out=RNA_CV_Summary
        mean=
            Mean_Sensitivity
            Mean_Specificity
            Mean_Accuracy
            Mean_PPV
            Mean_NPV

        std=
            SD_Sensitivity
            SD_Specificity
            SD_Accuracy
            SD_PPV
            SD_NPV;

run;

proc print data=RNA_CV_Summary noobs;

    var
        Mean_Sensitivity
        SD_Sensitivity
        Mean_Specificity
        SD_Specificity
        Mean_Accuracy
        SD_Accuracy
        Mean_PPV
        SD_PPV
        Mean_NPV
        SD_NPV;

    format
        Mean_Sensitivity
        SD_Sensitivity
        Mean_Specificity
        SD_Specificity
        Mean_Accuracy
        SD_Accuracy
        Mean_PPV
        SD_PPV
        Mean_NPV
        SD_NPV
        percent8.2;

    title
        "Final RNA Repeated Cross-Validation Summary";

run;

/* RNA: Find optimal cutoff using Youden Index Dataset: RNA_CV_ALLPRED Variables: Tumor = 1 Tumor, 0 Normal Pred_Prob = cross-validated predicted probability */

/* Step 1. Sort predicted probabilities from high to low */
proc sort data=RNA_CV_ALLPRED out=rna_cutoff_data;
    by descending Pred_Prob;
run;

/* Step 2. Evaluate every possible cutoff */
proc sql;
    create table rna_cutoff_eval as
    select 
        a.Pred_Prob as Cutoff,

        sum(case when b.Tumor=1 and b.Pred_Prob >= a.Pred_Prob 
                 then 1 else 0 end) as TP,

        sum(case when b.Tumor=0 and b.Pred_Prob < a.Pred_Prob 
                 then 1 else 0 end) as TN,

        sum(case when b.Tumor=0 and b.Pred_Prob >= a.Pred_Prob 
                 then 1 else 0 end) as FP,

        sum(case when b.Tumor=1 and b.Pred_Prob < a.Pred_Prob 
                 then 1 else 0 end) as FN

    from
        (select distinct Pred_Prob
         from rna_cutoff_data) as a,
        rna_cutoff_data as b

    group by a.Pred_Prob;
quit;

/* Step 3. Calculate performance measures + Youden Index */
data rna_cutoff_eval;
    set rna_cutoff_eval;

    Sensitivity = TP / (TP + FN);
    Specificity = TN / (TN + FP);

    Youden = Sensitivity + Specificity - 1;

    Accuracy = (TP + TN) / (TP + TN + FP + FN);

    if (TP + FP) > 0 then
        PPV = TP / (TP + FP);

    if (TN + FN) > 0 then
        NPV = TN / (TN + FN);

    format Sensitivity Specificity Accuracy PPV NPV Youden 8.4;
run;

/* Step 4. Find cutoff with maximum Youden Index */
proc sort data=rna_cutoff_eval
          out=rna_cutoff_sorted;
    by descending Youden;
run;

/* Step 5. Show the best cutoff */
title "RNA Optimal Cutoff Based on Maximum Youden Index";

proc print data=rna_cutoff_sorted(obs=10) noobs;
    var Cutoff
        Sensitivity
        Specificity
        Youden
        Accuracy
        PPV
        NPV
        TP TN FP FN;

    format Cutoff 8.4
           Sensitivity Specificity Youden
           Accuracy PPV NPV percent8.2;
run;

title;

/* Step 6. Save the optimal cutoff */
data rna_optimal_cutoff;
    set rna_cutoff_sorted(obs=1);
run;

/* Step 7. Final RNA prediction performance */
title "Final RNA Prediction Performance - Youden Optimal Cutoff";

proc print data=rna_optimal_cutoff noobs label;

    var Cutoff
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        Youden
        TP TN FP FN;

    label
        Cutoff     = "Optimal Cutoff"
        Sensitivity= "Sensitivity"
        Specificity= "Specificity"
        Accuracy   = "Accuracy"
        PPV        = "PPV"
        NPV        = "NPV"
        Youden     = "Youden Index";

    format Cutoff 8.4
           Sensitivity Specificity Accuracy
           PPV NPV percent8.2
           Youden 8.4;
run;

title;

/* RNA REPEATED 4-FOLD CROSS-VALIDATION Final performance summary Existing dataset: RNA_CV_ALLPRED Variables: Rep = repetition (1-10) Tumor = 1 Tumor, 0 Normal Pred_Prob = out-of-fold predicted probability */

/* STEP 1. Calculate AUC separately for each repetition */

ods exclude all;
ods output Association=RNA_AUC_RAW;

proc logistic data=RNA_CV_ALLPRED;
    by Rep;
    model Tumor(event='1') = Pred_Prob;
run;

ods exclude none;

/* Extract c-statistic = AUC */
data RNA_AUC;
    set RNA_AUC_RAW;

    if Label2 = "c";

    AUC = nValue2;

    keep Rep AUC;
run;

title "RNA Cross-Validated AUC by Repetition";

proc print data=RNA_AUC noobs;
    var Rep AUC;
    format AUC 8.4;
run;

title;

/* STEP 2. Evaluate all possible cutoffs WITHIN each repetition */

proc sql;

    create table RNA_REP_CUTOFF_EVAL as

    select
        a.Rep,
        a.Pred_Prob as Cutoff,

        sum(case
                when b.Tumor=1 and
                     b.Pred_Prob >= a.Pred_Prob
                then 1 else 0
            end) as TP,

        sum(case
                when b.Tumor=0 and
                     b.Pred_Prob < a.Pred_Prob
                then 1 else 0
            end) as TN,

        sum(case
                when b.Tumor=0 and
                     b.Pred_Prob >= a.Pred_Prob
                then 1 else 0
            end) as FP,

        sum(case
                when b.Tumor=1 and
                     b.Pred_Prob < a.Pred_Prob
                then 1 else 0
            end) as FN

    from
        (
        select distinct
            Rep,
            Pred_Prob
        from RNA_CV_ALLPRED
        ) as a

    inner join RNA_CV_ALLPRED as b

        on a.Rep = b.Rep

    group by
        a.Rep,
        a.Pred_Prob;

quit;

/* STEP 3. Calculate Youden Index and performance */

data RNA_REP_CUTOFF_EVAL;

    set RNA_REP_CUTOFF_EVAL;

    Sensitivity = TP / (TP + FN);

    Specificity = TN / (TN + FP);

    Youden =
        Sensitivity +
        Specificity - 1;

    Accuracy =
        (TP + TN) /
        (TP + TN + FP + FN);

    if (TP + FP) > 0 then
        PPV = TP / (TP + FP);

    if (TN + FN) > 0 then
        NPV = TN / (TN + FN);

run;

/* STEP 4. Select maximum Youden cutoff for EACH repetition */

proc sort data=RNA_REP_CUTOFF_EVAL
          out=RNA_REP_CUTOFF_SORTED;

    by Rep
       descending Youden
       descending Accuracy;

run;

/* Keep one optimal cutoff per repetition */
data RNA_REP_OPTIMAL;

    set RNA_REP_CUTOFF_SORTED;

    by Rep;

    if first.Rep;

run;

/* STEP 5. Merge AUC with optimal cutoff/performance */

proc sort data=RNA_REP_OPTIMAL;
    by Rep;
run;

proc sort data=RNA_AUC;
    by Rep;
run;

data RNA_CV_FINAL;

    merge
        RNA_REP_OPTIMAL
        RNA_AUC;

    by Rep;

run;

/* STEP 6. Show performance for all 10 repetitions */

title "RNA Prediction Performance by Cross-Validation Repetition";

proc print data=RNA_CV_FINAL noobs;

    var
        Rep
        AUC
        Cutoff
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        Youden;

    format
        AUC Cutoff Youden 8.4
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV percent8.2;

run;

title;

/* STEP 7. Mean ± SD across the 10 repetitions */

title "RNA Repeated 4-Fold Cross-Validation Summary";

proc means data=RNA_CV_FINAL
           n mean std min max
           maxdec=4;

    var
        AUC
        Cutoff
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        Youden;

run;

title;

/* STEP 8. Create publication-style summary dataset */

proc means data=RNA_CV_FINAL noprint;

    var
        AUC
        Cutoff
        Sensitivity
        Specificity
        Accuracy
        PPV
        NPV
        Youden;

    output out=RNA_CV_SUMMARY
        mean=
            Mean_AUC
            Mean_Cutoff
            Mean_Sensitivity
            Mean_Specificity
            Mean_Accuracy
            Mean_PPV
            Mean_NPV
            Mean_Youden

        std=
            SD_AUC
            SD_Cutoff
            SD_Sensitivity
            SD_Specificity
            SD_Accuracy
            SD_PPV
            SD_NPV
            SD_Youden;

run;

/* STEP 9. Final clean summary */

title "Final RNA Repeated Cross-Validation Performance";

proc print data=RNA_CV_SUMMARY noobs label;

    var
        Mean_AUC
        SD_AUC
        Mean_Cutoff
        SD_Cutoff
        Mean_Sensitivity
        SD_Sensitivity
        Mean_Specificity
        SD_Specificity
        Mean_Accuracy
        SD_Accuracy
        Mean_PPV
        SD_PPV
        Mean_NPV
        SD_NPV;

    label

        Mean_AUC         = "Mean CV AUC"
        SD_AUC           = "SD AUC"

        Mean_Cutoff      = "Mean Optimal Cutoff"
        SD_Cutoff        = "SD Cutoff"

        Mean_Sensitivity = "Mean Sensitivity"
        SD_Sensitivity   = "SD Sensitivity"

        Mean_Specificity = "Mean Specificity"
        SD_Specificity   = "SD Specificity"

        Mean_Accuracy    = "Mean Accuracy"
        SD_Accuracy      = "SD Accuracy"

        Mean_PPV         = "Mean PPV"
        SD_PPV           = "SD PPV"

        Mean_NPV         = "Mean NPV"
        SD_NPV           = "SD NPV";

    format
        Mean_AUC SD_AUC
        Mean_Cutoff SD_Cutoff 8.4

        Mean_Sensitivity SD_Sensitivity
        Mean_Specificity SD_Specificity
        Mean_Accuracy SD_Accuracy
        Mean_PPV SD_PPV
        Mean_NPV SD_NPV percent8.2;

run;

title;
