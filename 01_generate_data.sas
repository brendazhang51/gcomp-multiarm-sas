/*==============================================================================
  Program     : 01_generate_data.sas
  Project     : Implementing G-Computation for Multi-Arm Clinical Trials in SAS
                (PharmaSUG 2027)
  Purpose     : Simulate a four-arm trial with stratified permuted-block
                randomization, a binary Week 24 response with missing values,
                and multiply impute the missing responses.
  Input       : None (all data are simulated)
  Output      : data/sim_full.sas7bdat     all subjects, incl. simulation-only
                                           variables Y_FULL and P_TRUE
                data/analysis.sas7bdat     analysis dataset, Y partly missing
                data/analysis_mi.sas7bdat  20 stacked imputed datasets
  Requirements: SAS 9.4M5 or later, SAS/STAT
  Usage       : Set REPO below, then run 01 -> 02 -> 03 in order.
  Notes       : The data are fully simulated. Changing SEED or the order of
                random-number calls changes every reported result.
==============================================================================*/

/*--- User settings -----------------------------------------------------------*/
%let repo    = /path/to/gcomp-multiarm-sas;   /* local copy of the repository */

%let seed    = 20270122;                      /* master seed                  */
%let n       = 400;                           /* randomized subjects          */
%let blksize = 8;                             /* block size (2 per arm)       */
%let nimpute = 20;                            /* number of imputations        */
%let strat_p = 0.30, 0.20, 0.30, 0.20;        /* stratum prevalence (sum = 1) */

/*--- Libraries (folders are created if they do not exist) --------------------*/
options dlcreatedir;
libname gdata "&repo/data";


/*==============================================================================
  1. Enrollment: subjects enter sequentially and are assigned a stratum
==============================================================================*/
data subj;
  call streaminit(&seed);
  length USUBJID $11 STRATUM $9;
  do subjseq = 1 to &n;
    USUBJID = cats('SIM-', put(subjseq, z4.));
    STRATUM = catx(' ', 'Stratum', rand('table', &strat_p));
    output;
  end;
run;

/* Enrollment order within stratum */
proc sort data=subj; by STRATUM subjseq; run;

data subj;
  set subj;
  by STRATUM;
  if first.STRATUM then stratseq = 0;
  stratseq + 1;
run;


/*==============================================================================
  2. Randomization schedule: permuted blocks of 8 within each stratum
     (2 slots per arm, random order within block)
==============================================================================*/
data sched;
  call streaminit(&seed + 1);
  length STRATUM $9;
  do s = 1 to 4;
    STRATUM = catx(' ', 'Stratum', s);
    do BLOCK = 1 to ceil(&n / &blksize);       
      do slot = 1 to &blksize;
        ARMN = mod(slot - 1, 4);                
        u    = rand('uniform');
        output;
      end;
    end;
  end;
  keep STRATUM BLOCK ARMN u;
run;

proc sort data=sched; by STRATUM BLOCK u; run;

data sched;
  set sched;
  by STRATUM;
  if first.STRATUM then stratseq = 0;
  stratseq + 1;
  drop u;
run;

/* Each subject takes the next open slot in their stratum */
proc sql;
  create table randomized as
  select a.USUBJID, a.subjseq, a.STRATUM, b.BLOCK, b.ARMN
  from subj as a
       inner join sched as b
       on a.STRATUM = b.STRATUM and a.stratseq = b.stratseq
  order by a.subjseq;
quit;


/*==============================================================================
  3. Baseline value and Week 24 response
     True logit model:
       arm effects (log OR)   0, 0.45, 0.80, 1.20
       stratum effects        0, 0.30, -0.30, 0.50
       BASE                   -0.04*(BASE-53) + 0.001*(BASE-53)**2
     Missingness (MAR): depends on BASE and arm, higher on Placebo
==============================================================================*/
data sim_full;
  set randomized;
  if _n_ = 1 then call streaminit(&seed + 2);
  length ARMCD $11 AVISIT $8;

  ARMCD  = choosec(ARMN + 1, 'Placebo', 'Treatment A', 'Treatment B', 'Treatment C');
  AVISIT = 'Week 24';
  strat_n = input(scan(STRATUM, 2, ' '), 8.);

  BASE = round(rand('normal', 48 + 2*strat_n, 10), 0.1);

  eta    = -0.85
           + choosen(ARMN + 1, 0, 0.45, 0.80, 1.20)
           + choosen(strat_n, 0, 0.30, -0.30, 0.50)
           - 0.04  * (BASE - 53)
           + 0.001 * (BASE - 53)**2;
  P_TRUE = logistic(eta);
  Y_FULL = rand('bernoulli', P_TRUE);

  p_miss = logistic(-2.1 + 0.04*(BASE - 53) + 0.40*(ARMN = 0));
  if rand('uniform') < p_miss then Y = .;
  else Y = Y_FULL;

  label USUBJID = 'Unique Subject Identifier'
        STRATUM = 'Randomization Stratum'
        BLOCK   = 'Randomization Block within Stratum'
        ARMCD   = 'Planned Arm'
        ARMN    = 'Planned Arm (N)'
        AVISIT  = 'Analysis Visit'
        BASE    = 'Baseline Value'
        Y       = 'Week 24 Response (1 = Responder)'
        Y_FULL  = 'Week 24 Response, Complete (Simulation Only)'
        P_TRUE  = 'True Response Probability (Simulation Only)';
  drop strat_n eta p_miss;
run;

/* Analysis dataset: no simulation-only variables */
data analysis;
  set sim_full;
  keep USUBJID STRATUM BLOCK ARMCD ARMN AVISIT BASE Y;
run;


/*==============================================================================
  4. Multiple imputation of the missing response
     Only Y is missing (monotone pattern). The imputation model uses the
     analysis-model covariates.
==============================================================================*/
proc mi data=analysis nimpute=&nimpute seed=%eval(&seed + 3) out=analysis_mi;
  class ARMCD STRATUM Y;
  monotone logistic(Y = ARMCD STRATUM BASE);
  var ARMCD STRATUM BASE Y;
run;

proc sort data=analysis_mi; by _IMPUTATION_ USUBJID; run;


/*==============================================================================
  5. Data checks
==============================================================================*/
title '5a. Arm balance within stratum';
proc freq data=analysis;
  tables STRATUM*ARMCD / nopercent nocol norow;
run;

title '5b. Missingness and observed response by arm';
proc sql;
  select ARMCD,
         count(*)                         as n_rand,
         nmiss(Y)                         as n_miss,
         calculated n_miss / count(*)     as pct_miss  format=percent8.1,
         mean(Y)                          as resp_obs  format=8.3,
         mean(Y_FULL)                     as resp_full format=8.3
  from sim_full
  group by ARMN, ARMCD
  order by ARMN;
quit;

title '5c. Responders and non-responders in every arm x stratum cell (imputation 1)';
proc freq data=analysis_mi;
  where _IMPUTATION_ = 1;
  tables STRATUM*ARMCD*Y / nopercent nocol;
run;

title '5d. Imputed datasets: equal N, no missing Y';
proc means data=analysis_mi n nmiss maxdec=0;
  class _IMPUTATION_;
  var Y BASE;
run;
title;


/*==============================================================================
  6. Save
==============================================================================*/
proc copy in=work out=gdata memtype=data;
  select sim_full analysis analysis_mi;
run;
