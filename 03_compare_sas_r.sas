/*==============================================================================
  Program     : 03_compare_sas_r.sas
  Project     : Implementing G-Computation for Multi-Arm Clinical Trials in SAS
                (PharmaSUG 2027)
  Purpose     : Compare SAS and R RobinCar estimates and standard errors
                for the first completed dataset.
  Input       : output/sas_imp1_results.sas7bdat
                (from 02_gcomp_analysis.sas)
                output/r_imp1_results.csv
                (from 03_validate_robincar.R)
  Output      : output/cmp_sas_r.sas7bdat
                output/table4_sas_r_validation.sas7bdat
                output/table4_sas_r_validation.csv
  Requirements: Base SAS
  Usage       : Run after 02_gcomp_analysis.sas and 03_validate_robincar.R.
==============================================================================*/

/*--- User settings ----------------------------------------------------------*/

%let repo      = /path/to/gcomp-multiarm-sas;

%let k         = 4;
%let ctrl      = Placebo;
%let arms      = "Placebo","Treatment A","Treatment B","Treatment C";
%let criterion = 1e-7;


/*--- Library ----------------------------------------------------------------*/

libname gout "&repo/output";


/*==============================================================================
  1. Read SAS results for the first completed dataset
==============================================================================*/

data sas_res;
  set gout.sas_imp1_results;
  keep type arm measure estimate se;
run;

proc sort data=sas_res;
  by type arm measure;
run;


/*==============================================================================
  2. Read R RobinCar results
==============================================================================*/

proc import datafile="&repo/output/r_imp1_results.csv"
            out=r_raw
            dbms=csv replace;
  guessingrows=max;
run;

/* Same lengths as the SAS results, so the BY variables match exactly */
data r_res;
  length type $8 measure $6;
  set r_raw;
  keep type arm measure estimate se;
run;

proc sort data=r_res;
  by type arm measure;
run;


/*==============================================================================
  3. Numerical comparison
==============================================================================*/

title "SAS vs. R RobinCar: Imputation 1 (criterion = &criterion)";

proc compare base=r_res
             compare=sas_res
             criterion=&criterion
             method=absolute
             listall;
  id type arm measure;
  var estimate se;
run;

title;


/*==============================================================================
  4. Construct side-by-side comparison dataset
==============================================================================*/

data cmp_sas_r;
  length measure_lbl $20 comparison $60;

  merge sas_res(in=in_sas
                rename=(estimate=est_sas se=se_sas))
        r_res(in=in_r
              rename=(estimate=est_r se=se_r));
  by type arm measure;

  /* Check that each result is available in both implementations */
  matched = in_sas and in_r;

  /* Absolute numerical differences */
  diff_est = abs(est_sas - est_r);
  diff_se  = abs(se_sas - se_r);

  /* Check numerical tolerance */
  if matched and nmiss(est_sas, est_r, se_sas, se_r)=0 then
    pass = (diff_est <= &criterion and diff_se <= &criterion);
  else pass = 0;

  /* Order effect measures */
  select (measure);
    when ('theta') measure_n = 1;
    when ('RD')    measure_n = 2;
    when ('logRR') measure_n = 3;
    when ('logOR') measure_n = 4;
    otherwise      measure_n = .;
  end;

  measure_lbl = choosec(measure_n,
                       'Standardized risk',
                       'RD',
                       'Log RR',
                       'Log OR');

  /* Treatment labels */
  array _arm[&k] $40 _temporary_ (&arms);

  if type = 'arm' then
    comparison = _arm[arm];
  else
    comparison = catx(' ', _arm[arm], 'vs', "&ctrl");

run;

proc sort data=cmp_sas_r;
  by measure_n arm;
run;


/*==============================================================================
  5. Validation summary
==============================================================================*/

title 'Numerical validation summary: Imputation 1';

proc sql;
  select count(*)      as n_rows,
         sum(matched)  as n_matched,
         sum(pass)     as n_pass,
         max(diff_est) as max_diff_est format=e12.5,
         max(diff_se)  as max_diff_se  format=e12.5
  from cmp_sas_r;
quit;

title;


/*==============================================================================
  6. Save comparison dataset and Table 4
==============================================================================*/

/* Full comparison dataset, including numerical differences */

data gout.cmp_sas_r;
  set cmp_sas_r;
run;


/* Table 4: Numerical comparison of SAS and R RobinCar */

data gout.table4_sas_r_validation;

  retain measure_lbl comparison est_sas est_r se_sas se_r;

  set cmp_sas_r;

  keep measure_lbl comparison
       est_sas est_r se_sas se_r;

  label measure_lbl = 'Measure'
        comparison  = 'Arm or comparison'
        est_sas     = 'SAS estimate'
        est_r       = 'R estimate'
        se_sas      = 'SAS SE'
        se_r        = 'R SE';

  format est_sas est_r se_sas se_r 10.6;

run;


/* Export publication table */

proc export data=gout.table4_sas_r_validation
            outfile="&repo/output/table4_sas_r_validation.csv"
            dbms=csv replace;
run;
