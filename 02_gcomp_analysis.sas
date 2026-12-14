/*==============================================================================
  Program     : 02_gcomp_analysis.sas
  Project     : Implementing G-Computation for Multi-Arm Clinical Trials in SAS
                (PharmaSUG 2027)
  Purpose     : G-computation for a four-arm trial with a binary endpoint:
                logistic working model, counterfactual scoring, standardized
                risks, design-adjusted variance under stratified permuted-block
                randomization, delta-method contrasts and Rubin's rules.
  Input       : data/analysis.sas7bdat, data/analysis_mi.sas7bdat
                (from 01_generate_data.sas)
  Output      : output/lr_param        logistic coefficients, by imputation
                output/lr_conv         logistic convergence status
                output/gc_arm          standardized risks and SEs, by imputation
                output/gc_contrast     RD, log RR, log OR and SEs, by imputation
                output/gc_rd_vcov      covariance of the RDs, by imputation
                output/gc_diag         re-centering diagnostic, by imputation
                output/pool_arm        pooled standardized risks
                output/pool_contrast   pooled contrasts (design-adjusted and SR)
                output/pool_cond_or    pooled conditional log ORs
                output/table1_characteristics    paper Table 1 (SAS and CSV)
                output/table2_standardized_risks paper Table 2 (SAS and CSV)
                output/table3_treatment_effects  paper Table 3 (SAS and CSV)
                output/sas_imp1_results          imputation 1 results for the
                                                 SAS-R comparison (SAS and CSV)
                data/imp1.csv                    first imputed dataset, input
                                                 to 03_validate_robincar.R
  Requirements: SAS 9.4M5 or later, SAS/STAT, SAS/IML
  Usage       : Set REPO below, then run after 01_generate_data.sas.
  Method      : Working model  Y ~ ARMCD + STRATUM + BASE (logit link, ML).
                Variance       Ye, Bannick, Yi and Shao (2023) with the
                               stratified permuted-block correction of
                               Bannick et al. (2025), as implemented in the
                               R package RobinCar (robincar_glm,
                               variance_type = 1).
==============================================================================*/

/*--- User settings -----------------------------------------------------------*/
%let repo     = /path/to/gcomp-multiarm-sas;   /* local copy of the repository */

%let k        = 4;                                                   /* arms   */
%let ctrl     = Placebo;                                             /* control */
%let arms     = "Placebo","Treatment A","Treatment B","Treatment C"; /* control first   */
%let strata   = "Stratum 1","Stratum 2","Stratum 3","Stratum 4";     /* reference first */
%let response = Y;
%let baseline = BASE;

/*--- Libraries (folders are created if they do not exist) --------------------*/
options dlcreatedir;
libname gdata "&repo/data";
libname gout  "&repo/output";


/*==============================================================================
  0. Input check
==============================================================================*/
data mi;
  set gdata.analysis_mi;
run;

/* Stop if any level is unmapped or any analysis value is missing */
data _null_;
  set mi end=eof;
  if ARMCD not in (&arms) or STRATUM not in (&strata)
     or missing(&response) or missing(&baseline)
     or &response not in (0, 1) then n_bad + 1;
  if eof and n_bad > 0 then do;
    put "ERROR: " n_bad "records have unmapped ARMCD/STRATUM, missing values, or a non 0/1 response.";
    abort cancel;
  end;
run;

proc sort data=mi; by _IMPUTATION_ USUBJID; run;


/*==============================================================================
  1. Logistic working model, one fit per imputation
==============================================================================*/
ods graphics off;
ods exclude all;                         /* ODS OUTPUT data sets still created */
proc logistic data=mi;
  by _IMPUTATION_;
  class ARMCD(ref="&ctrl") STRATUM(ref=first) / param=ref;
  model &response(event='1') = ARMCD STRATUM &baseline / gconv=1e-12;
  store out=work.lr_store;
  ods output ParameterEstimates=lr_param
             ConvergenceStatus=lr_conv;
run;
ods exclude none;


/*==============================================================================
  2. Counterfactual scoring grid
     Each subject is copied once per arm; baseline values are unchanged.
==============================================================================*/
data score_grid;
  set mi(rename=(ARMCD=obs_arm));
  length ARMCD $40;
  array _arm[&k] $40 _temporary_ (&arms);
  do target = 1 to &k;
    ARMCD = _arm[target];
    output;
  end;
run;

/* The item store holds one model per imputation */
proc plm restore=work.lr_store noprint;
  score data=score_grid out=scored predicted=pred_prob / ilink;
run;

/* One row per subject: p1-p&k = predicted risk under each arm */
proc sort data=scored; by _IMPUTATION_ USUBJID target; run;

proc transpose data=scored out=pred_wide(drop=_name_) prefix=p;
  by _IMPUTATION_ USUBJID obs_arm STRATUM &response;
  id target;
  var pred_prob;
run;


/*==============================================================================
  3. Standardized risks, design-adjusted variance and contrasts (SAS/IML)
     Uses the above predictions.
==============================================================================*/
proc iml;
  use pred_wide;
    read all var {_IMPUTATION_}  into imp_all;
    read all var ("p1":"p&k")    into p_all;
    read all var {&response}     into y_all;
    read all var {obs_arm}       into arm_all;
    read all var {STRATUM}       into str_all;
  close pred_wide;

  arm_lev = {&arms};                 /* column vector, control first */
  str_lev = {&strata};
  k       = nrow(arm_lev);
  ns      = nrow(str_lev);
  imps    = unique(imp_all);
  free out_arm out_con out_vcov out_diag;

  do ii = 1 to ncol(imps);
    rows   = loc(imp_all = imps[ii]);
    mu_hat = p_all[rows, ];          /* n x k predicted risks */
    y      = y_all[rows];
    n      = nrow(y);

    /* Arm and stratum indices */
    arm = j(n, 1, 0);
    do a = 1 to k;
      idx = loc(arm_all[rows] = arm_lev[a]);
      if ncol(idx) > 0 then arm[idx] = a;
    end;
    stratum = j(n, 1, 0);
    do s = 1 to ns;
      idx = loc(str_all[rows] = str_lev[s]);
      if ncol(idx) > 0 then stratum[idx] = s;
    end;

    /* 3a. Standardized risks.
       Re-centering within the observed arm reproduces RobinCar's AIPW
       estimate; with a logit link and arm indicators, cent is ~0.        */
    mu_tilde    = mu_hat;
    cent        = j(k, 1, .);
    pi          = j(k, 1, .);
    theta       = j(k, 1, .);
    theta_g     = j(k, 1, .);
    obs_mu      = j(n, 1, .);
    do a = 1 to k;
      ia            = loc(arm = a);
      cent[a]       = mean(mu_hat[ia, a]) - mean(y[ia]);
      mu_tilde[, a] = mu_hat[, a] - cent[a];
      pi[a]         = ncol(ia) / n;
      theta[a]      = mean(mu_tilde[, a]);
      theta_g[a]    = mean(mu_hat[, a]);
      obs_mu[ia]    = mu_tilde[ia, a];
    end;

    /* 3b. Simple-randomization component V_SR (RobinCar variance_type = 1,
           n-1 denominators)                                              */
    var_mu   = cov(mu_tilde);
    cov_y_mu = j(k, k, .);
    diag_v   = j(k, 1, .);
    do a = 1 to k;
      ia = loc(arm = a);
      na = ncol(ia);
      yc = y[ia] - mean(y[ia]);
      mc = mu_tilde[ia, ] - repeat(mean(mu_tilde[ia, ]), na, 1);
      cov_y_mu[a, ] = yc` * mc / (na - 1);
      diag_v[a]     = sum(yc # yc) / (na - 1) / pi[a]
                    + (var_mu[a, a] - 2 * cov_y_mu[a, a]) / pi[a];
    end;
    v_sr = diag(diag_v) + cov_y_mu + cov_y_mu` - var_mu;

    /* 3c. Permuted-block correction V_PB (Omega_Z = 0 for permuted blocks) */
    omega = diag(pi) - pi * pi`;
    v_pb  = j(k, k, 0);
    do s = 1 to ns;
      p_s = sum(stratum = s) / n;
      r_s = j(k, k, 0);
      do a = 1 to k;
        ias = loc((arm = a) # (stratum = s));
        if ncol(ias) = 0 then do;
          print "ERROR: empty ARMCD x STRATUM cell in imputation" (imps[ii]);
          abort;
        end;
        r_s[a, a] = mean(y[ias] - obs_mu[ias]) / pi[a];
      end;
      v_pb = v_pb + p_s * r_s * omega * r_s;
    end;

    sigma_pb = (v_sr - v_pb) / n;      /* design-adjusted (primary)        */
    sigma_sr = v_sr / n;               /* simple randomization (sensitivity) */

    do a = 1 to k;
      out_arm = out_arm // (imps[ii] || a || theta[a] || theta_g[a] || cent[a]
                            || sqrt(sigma_pb[a, a]) || sqrt(sigma_sr[a, a]));
    end;

    /* 3d. Contrasts vs control: RD, log RR, log OR (delta method) */
    t0 = theta[1];
    do a = 2 to k;
      ta   = theta[a];
      e0   = j(k, 1, 0);  e0[1] = 1;
      ea   = j(k, 1, 0);  ea[a] = 1;
      grad = (ea - e0) || (ea/ta - e0/t0) || (ea/(ta*(1-ta)) - e0/(t0*(1-t0)));
      est  = (ta - t0) // log(ta/t0) // log((ta/(1-ta)) / (t0/(1-t0)));
      do m = 1 to 3;
        gm = grad[, m];
        out_con = out_con // (imps[ii] || a || m || est[m]
                              || sqrt(gm` * sigma_pb * gm) || sqrt(gm` * sigma_sr * gm));
      end;
    end;

    /* 3e. Covariance of the k-1 RDs (for joint inference if needed) */
    h   = -j(k-1, 1, 1) || I(k-1);
    vrd = h * sigma_pb * h`;
    do a = 1 to k-1;
      do b = 1 to k-1;
        out_vcov = out_vcov // (imps[ii] || a+1 || b+1 || vrd[a, b]);
      end;
    end;

    out_diag = out_diag // (imps[ii] || n || max(abs(cent)));
  end;

  cn = {"_IMPUTATION_" "arm" "theta" "theta_g" "cent" "se_pb" "se_sr"};
  create gc_arm from out_arm[colname=cn];          append from out_arm;  close gc_arm;

  cn = {"_IMPUTATION_" "arm" "measure_n" "estimate" "se_pb" "se_sr"};
  create gc_contrast from out_con[colname=cn];     append from out_con;  close gc_contrast;

  cn = {"_IMPUTATION_" "arm_row" "arm_col" "covariance"};
  create gc_rd_vcov from out_vcov[colname=cn];     append from out_vcov; close gc_rd_vcov;

  cn = {"_IMPUTATION_" "n" "max_abs_cent"};
  create gc_diag from out_diag[colname=cn];        append from out_diag; close gc_diag;
quit;

/* Labels */
data gc_arm;
  set gc_arm;
  length arm_label $40;
  array _arm[&k] $40 _temporary_ (&arms);
  arm_label = _arm[arm];
  label theta   = 'Standardized risk (AIPW, re-centered)'
        theta_g = 'Standardized risk (mean of predictions)'
        cent    = 'Re-centering term'
        se_pb   = 'SE, permuted-block'
        se_sr   = 'SE, simple randomization';
run;

data gc_contrast;
  set gc_contrast;
  length comparison $60 measure $6;
  array _arm[&k] $40 _temporary_ (&arms);
  comparison = catx(' ', _arm[arm], 'vs', "&ctrl");
  measure    = choosec(measure_n, 'RD', 'logRR', 'logOR');
run;


/*==============================================================================
  4. Diagnostics
==============================================================================*/
title '4a. PROC LOGISTIC convergence (Status = 0: converged)';
proc freq data=lr_conv;
  tables Status / nocum;
run;

title '4b. Maximum |re-centering term| by imputation (~0: standardized = AIPW)';
proc means data=gc_diag n min max maxdec=12;
  var n max_abs_cent;
run;
title;


/*==============================================================================
  5. Rubin's rules (PROC MIANALYZE)
     RD on the original scale; RR and OR on the log scale.
==============================================================================*/
/* 5a. Contrasts, design-adjusted (PB) and simple-randomization (SR) SEs */
data con_long;
  set gc_contrast;
  length variance $2;
  variance = 'PB';  stderr = se_pb;  output;
  variance = 'SR';  stderr = se_sr;  output;
  keep _IMPUTATION_ arm comparison measure_n measure variance estimate stderr;
run;

proc sort data=con_long; by variance arm measure_n _IMPUTATION_; run;

ods exclude all;
proc mianalyze data=con_long;
  by variance arm comparison measure_n measure;
  modeleffects estimate;
  stderr stderr;
  ods output ParameterEstimates=pool_contrast;
run;

/* 5b. Standardized risks */
proc sort data=gc_arm out=arm_long; by arm arm_label _IMPUTATION_; run;

proc mianalyze data=arm_long;
  by arm arm_label;
  modeleffects theta;
  stderr se_pb;
  ods output ParameterEstimates=pool_arm;
run;

/* 5c. Conditional log ORs (treatment coefficients) */
data cond_long;
  set lr_param;
  where upcase(Variable) = 'ARMCD';
  array _arm[&k] $40 _temporary_ (&arms);
  do arm = 2 to &k;
    if strip(ClassVal0) = _arm[arm] then leave;
  end;
run;

proc sort data=cond_long; by arm _IMPUTATION_; run;

proc mianalyze data=cond_long;
  by arm;
  modeleffects Estimate;
  stderr StdErr;
  ods output ParameterEstimates=pool_cond_or;
run;
ods exclude none;


/*==============================================================================
  6. Paper tables 
     Table 1   characteristics of the simulated trial
     Table 2   standardized response probabilities
     Table 3   marginal and conditional treatment effects
==============================================================================*/
/*--- Table 1 ---------------------------------------------------------------*/
proc sql;
  create table t1_n as
  select ARMN, count(*) as n, mean(BASE) as base_mean, std(BASE) as base_sd,
         nmiss(Y) as n_miss, mean(Y) as resp_obs
  from gdata.analysis group by ARMN
  union all
  select 99 as ARMN, count(*), mean(BASE), std(BASE), nmiss(Y), mean(Y)
  from gdata.analysis;

  create table t1_str as
  select a.ARMN, a.STRATUM, count(*) as n_str
  from gdata.analysis as a group by a.ARMN, a.STRATUM
  union all
  select 99 as ARMN, STRATUM, count(*) from gdata.analysis group by STRATUM;
quit;

proc sql;
  create table t1_long as
  select ARMN, 1 as row, 'Randomized subjects, N' as characteristic length=40,
         strip(put(n, 8.)) as cell length=40
  from t1_n
  union all
  select ARMN, 2, 'Baseline value, mean (SD)',
         cat(strip(put(base_mean, 8.1)), ' (', strip(put(base_sd, 8.1)), ')')
  from t1_n
  union all
  select ARMN, 3, 'Randomization stratum, n (%)', ' '
  from t1_n
  union all
  select s.ARMN, 3 + input(scan(s.STRATUM, 2, ' '), 8.), cat('   ', s.STRATUM),
         cat(strip(put(s.n_str, 8.)), ' (', strip(put(100*s.n_str/n.n, 8.1)), ')')
  from t1_str as s inner join t1_n as n on s.ARMN = n.ARMN
  union all
  select ARMN, 8, 'Missing Week 24 response, n (%)',
         cat(strip(put(n_miss, 8.)), ' (', strip(put(100*n_miss/n, 8.1)), ')')
  from t1_n
  union all
  select ARMN, 9, 'Observed response, %', strip(put(100*resp_obs, 8.1))
  from t1_n;
quit;

proc sort data=t1_long; by row characteristic ARMN; run;

proc transpose data=t1_long out=t1_char(drop=_name_) prefix=arm_;
  by row characteristic;
  id ARMN;
  var cell;
run;

/*--- Table 2 ---------------------------------------------------------------*/
data t2_risk;
  set pool_arm;
  length prob se ci $25;
  prob = strip(put(100*Estimate, 8.2));
  se   = strip(put(100*StdErr,   8.2));
  ci   = cat('(', strip(put(100*LCLMean, 8.2)), ', ', strip(put(100*UCLMean, 8.2)), ')');
run;

/*--- Table 3 ---------------------------------------------------------------*/
data t3_long;
  length measure $6 cell $40;
  set pool_contrast(where=(variance = 'PB')) pool_cond_or(in=in_cond);
  if in_cond then measure = 'condOR';
  if measure = 'RD' then do;
    est = Estimate;       lcl = LCLMean;       ucl = UCLMean;
  end;
  else do;
    est = exp(Estimate);  lcl = exp(LCLMean);  ucl = exp(UCLMean);
  end;
  cell = cat(strip(put(est, 8.3)), ' (', strip(put(lcl, 8.3)), ', ',
             strip(put(ucl, 8.3)), ')');
  keep arm measure cell;
run;

proc sort data=t3_long; by arm measure; run;

proc transpose data=t3_long out=t3_effect(drop=_name_);
  by arm;
  id measure;
  var cell;
run;

data t3_effect;
  set t3_effect;
  length comparison $60;
  array _arm[&k] $40 _temporary_ (&arms);
  comparison = catx(' ', _arm[arm], 'vs', "&ctrl");
run;


/*==============================================================================
  7. Save analysis outputs and paper tables 
==============================================================================*/
proc copy in=work out=gout memtype=data;
  select lr_param lr_conv
         gc_arm gc_contrast gc_rd_vcov gc_diag
         pool_arm pool_contrast pool_cond_or;
run;

/* Use the final manuscript table numbers for permanent outputs. */
data gout.table1_characteristics;
  retain characteristic placebo trt_a trt_b trt_c overall;
  set t1_char(rename=(arm_0=placebo arm_1=trt_a arm_2=trt_b arm_3=trt_c arm_99=overall));
  keep characteristic placebo trt_a trt_b trt_c overall;
run;

data gout.table2_standardized_risks;
  retain arm_label prob se ci;
  set t2_risk;
  keep arm_label prob se ci;
run;

data gout.table3_treatment_effects;
  retain comparison RD logRR logOR condOR;
  set t3_effect;
  keep comparison RD logRR logOR condOR;
run;

/* Export publication tables to csv */
proc export data=gout.table1_characteristics
  outfile="&repo/output/table1_characteristics.csv"
  dbms=csv replace;
run;

proc export data=gout.table2_standardized_risks
  outfile="&repo/output/table2_standardized_risks.csv"
  dbms=csv replace;
run;

proc export data=gout.table3_treatment_effects
  outfile="&repo/output/table3_treatment_effects.csv"
  dbms=csv replace;
run;

/*==============================================================================
  8. Inputs for the SAS-R numerical comparison (first imputation)
==============================================================================*/
/* First imputed dataset for R (kept in data/ so the R script runs without SAS) */
data imp1;
  set mi(where=(_IMPUTATION_ = 1));
  keep USUBJID ARMCD STRATUM &baseline &response;
run;

proc export data=imp1
  outfile="&repo/data/imp1.csv"
  dbms=csv replace;
run;

/* SAS results for imputation 1 */

data gout.sas_imp1_results;
  length type $8 measure $6;
  set gc_arm(where=(_IMPUTATION_ = 1) in=inarm)
      gc_contrast(where=(_IMPUTATION_ = 1));
  if inarm then do;
    type = 'arm';
    measure = 'theta';
    estimate = theta;
  end;
  else type = 'contrast';
  se = se_pb;
  keep type arm measure estimate se;
run;

proc sort data=gout.sas_imp1_results;
  by type arm measure;
run;

proc export data=gout.sas_imp1_results
  outfile="&repo/output/sas_imp1_results.csv"
  dbms=csv replace;
run;
