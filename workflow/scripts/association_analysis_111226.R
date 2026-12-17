###############################################################################
# PRS-lipid association testing
# Integrated into the PRScs Snakemake pipeline.
# Author: jaenice94  
# Date: 2026-12-11
# Runs once as an aggregation step: reads every scored .profile, builds the
# PRS matrix, and fits lipid ~ PRS + covariates & lipid ~ covariates models
# update: include option for relatedness
###############################################################################

library(data.table);library(dplyr)

# ---------------------------------------------------
# ------------------ SETTING UP ---------------------
# ---------------------------------------------------

profiles_vec <- unlist(snakemake@input[["profiles"]]) #read .profiles
phenotypes <- unlist(snakemake@params[["phenotypes"]]) #list of phenotypes
metabolites_file <- snakemake@input[["metabolites"]]
metadata_file <- snakemake@input[["metadata"]]
cohort <- snakemake@params[["cohort"]]
platform <- snakemake@params[["platform"]]
model_label <- snakemake@params[["model_label"]]
related <- snakemake@params[["related"]]

cont_covs <- tolower(unlist(snakemake@params[["cov"]]))
cat_covs <- tolower(unlist(snakemake@params[["catcov"]]))

if (!related %in% c("Yes", "No")) stop("related must be 'Yes' or 'No'.")
if (related == "Yes") library(geepack)

#order is as in samplesheet 
names(profiles_vec) <- phenotypes

#summary
message(cohort, " / ", platform, " / ", model_label, " / related=", related)
message("Continuous covariates: ", paste(cont_covs, collapse=", "))
message("Categorical covariates: ", paste(cat_covs, collapse=", "))


# ---------------------------------------------------
# ---------------- READING IN DATA ------------------
# ---------------------------------------------------

metabolites <- fread(metabolites_file, colClasses= c(IID = "character"))

metadata <- fread(
    metadata_file,
    colClasses = c(
        IID = "character",
        if (related == "Yes") c(FID = "character")
    )
)

#convert all column names to lower case
colnames(metabolites) <- tolower(colnames(metabolites))
colnames(metadata) <- tolower(colnames(metadata))


# ---------------------------------------------------
# ---------------- Input validation -----------------
# ---------------------------------------------------

required_metadata <- unique(c("iid", "age", "bmi", "sex", cont_covs, cat_covs,
    if (related == "Yes") "fid"
))


missing_metadata <- setdiff(required_metadata, names(metadata))
if (length(missing_metadata)) {
    stop("Missing required metadata columns: ", paste(missing_metadata, collapse=", "))
}
if (!all(na.omit(metadata$sex) %in% c(1, 2))) {
    stop("Sex must be coded 1=male, 2=female.")
}

metadata <- metadata %>%
    select(all_of(required_metadata))

metadata <- metadata %>% mutate(
    across(all_of(cont_covs), as.numeric),
    across(all_of(cat_covs), as.factor)
)

# ---------------------------------------------------
# ------------------ MERGING DATA -------------------
# ---------------------------------------------------

metabolite_names <- setdiff(names(metabolites), c("iid", "fid"))

# Use the FID in the metadata, not in the metabolite file.
metabolite_meta <- merge(metabolites %>% select(-any_of("fid")), metadata, by="iid")


#merge PRS-profiles into one file
PRS <- NULL
for (p in phenotypes) {
	dt <- fread(profiles_vec[[p]], colClasses= c(IID = "character")) 
	names(dt) <- tolower(names(dt))


	dt <- dt %>%
		transmute(iid, !!p := prs_sum)

	PRS <- if (is.null(PRS)) dt else inner_join(PRS, dt, by = "iid")
}

metabolite_meta_PRS <- merge(metabolite_meta, PRS, by = "iid")

prs_map <- setNames(phenotypes, phenotypes)

if (related == "Yes") {
	n_before <- nrow(metabolite_meta_PRS)
	metabolite_meta_PRS <- metabolite_meta_PRS %>% filter(!is.na(fid)) %>% arrange(fid)
	message("Removed ", n_before - nrow(metabolite_meta_PRS), " individuals with missing FID. ")
}

#derive age^2 and sex * bmi and sex * age, using 0/1 as dummy variables for sex
metabolite_meta_PRS <- metabolite_meta_PRS %>% mutate(
	age_sq = age^2,
	sex_bmi = (as.numeric(as.character(sex)) - 1) * bmi,
	sex_age = (as.numeric(as.character(sex)) - 1) * age
	)

# ---------------------------------------------------
# ------------------ Define covariates --------------
# ---------------------------------------------------

#covariates for combined analyses
all_covs <- c(cont_covs, cat_covs, "age_sq", "sex_bmi", "sex_age")

#covariates for sex-stratified analyses
all_covs_no_sex <- setdiff(all_covs, c("sex", "sex_bmi", "sex_age"))

#to scale (all continuous and derived variables)
to_scale_covs <- c(cont_covs, "age_sq", "sex_bmi", "sex_age")

#scale PRS in the combined cohort
metabolite_meta_PRS <- metabolite_meta_PRS %>%
    mutate(
        across(all_of(phenotypes), ~ as.numeric(scale(.x)))
    )


#ensure all individuals have valid PRS values
if (any(!is.finite(as.matrix(metabolite_meta_PRS %>% select(all_of(phenotypes))
	)))){
	stop("Missing or non-finite PRS values detected")
}

# ---------------------------------------------------
# ----------- OS-LEVEL GEE TIMEOUT HELPER -----------
# ---------------------------------------------------
# -> from Floris script
# withTimeout() from R.utils cannot interrupt compiled C/Fortran code
# (geepack's IWLS solver), so we fork the geeglm() call into a child
# process via parallel::mcparallel(). The parent waits up to timeout_sec
# seconds; if mccollect() returns NULL (child still running), we send
# SIGKILL to the child (which DOES interrupt C code), reap the zombie,
# and return NULL to signal a timeout to the caller.
#
# parallel is a base-R package — no installation required.

run_gee_timed <- function(formula, data, id_col, family, timeout_sec = 120, label = "") {
  # id_col: string column name (e.g. "fid") — extracted from data inside the child
  # so it always matches the rows of the (possibly filtered) data frame passed in.
  # Formula converted to string to avoid parent-environment serialisation issues.
  formula_str <- deparse(formula, width.cutoff = 500L)
  family_str  <- if (identical(family, gaussian) ||
                     (is.list(family) && identical(family$family, "gaussian"))) "gaussian" else "binomial"

  job <- parallel::mcparallel({
    # Redirect child's stdout to /dev/null so it doesn't write to parent's sink()
    # connection. Keep stderr open — errors are returned as values, not printed.
    sink(file = "/dev/null")
    on.exit(try(sink(), silent = TRUE))
    tryCatch({
      fml <- as.formula(paste(formula_str, collapse = " "))
      fam <- if (family_str == "gaussian") gaussian else binomial
      id <- as.integer(factor(data[[id_col]])) #changed to work on both numerical / alphanumerical identifiers
      geepack::geeglm(fml, data = data, id = id,
                      family = fam, corstr = "exchangeable")
    }, error = function(e) {
      # Return error as a value so mccollect() can deliver it to the parent
      structure(list(message = conditionMessage(e)), class = c("gee_error", "error", "condition"))
    })
  })

  result <- parallel::mccollect(job, wait = FALSE, timeout = timeout_sec)
  if (is.null(result)) {
    tools::pskill(job$pid, signal = tools::SIGKILL)
    parallel::mccollect(job, wait = TRUE)   # reap zombie
    message("geeglm timed out (>", timeout_sec, "s) for ", label, " — skipping.")
    return(NULL)
  }
  res <- result[[1]]
  if (inherits(res, "gee_error") || inherits(res, "error")) {
    message("geeglm failed for ", label, ": ", res$message)
    return(NULL)
  }
  res
}

# ---------------------------------------------------
# ----------------Covariates-only--------------------
# ---------------------------------------------------

# fit baseline:  metabolite ~ covariates once for complete-cases (all PRS should have the same individuals)
fit_baseline_lm <- function(metabolite_names, data, covar_terms){
	rhs_baseline <- paste(covar_terms, collapse = " + ") #extract covariates and bring to formula format

	#for each metabolite build a lm with this formula; combine all the data.frames into one
	do.call(rbind, lapply(metabolite_names, function(x) {

		dat_complete <- data %>%
		    select(all_of(c(x, covar_terms))) %>%
		    filter(complete.cases(.)) %>%
		    filter(is.finite(.data[[x]]))

		dat_complete <- dat_complete %>%
			mutate(
				across(
					all_of(intersect(covar_terms, to_scale_covs)),
					~ as.numeric(scale(.x))
				)
			)

		dat_complete <- droplevels(as.data.frame(dat_complete))

		metabol_fomula <- as.formula(paste(x, "~", rhs_baseline))

		model_label_log <- paste("Baseline", x, sep = " / ")


		message("Fitting LM: ", model_label_log)



		mod_baseline <- tryCatch(
			lm(formula = metabol_fomula, data = dat_complete),
			error = function(e){
				message("lm failed for ", model_label_log, ": ", e$message)
				return(NULL)
			}
		)

		if (is.null(mod_baseline)){

			message("Baseline results for ", x, " set to NA due to model failure.")

			return(data.frame(
			metabolite=x, 
			Adj_r_sq_baseline = NA_real_,
			r_squared_baseline= NA_real_,
			stringsAsFactors = FALSE
			))
		}

		s_baseline <- summary(mod_baseline)

		data.frame(
			metabolite=x, 
			Adj_r_sq_baseline = s_baseline$adj.r.squared,
			r_squared_baseline= s_baseline$r.squared,
			stringsAsFactors = FALSE
		)
	}))
}



fit_baseline_gee <- function(metabolite_names, data, covar_terms){

	rhs_baseline <- paste(covar_terms, collapse = " + ") 


	do.call(rbind, lapply(metabolite_names, function(x) {

		dat_complete <- data %>%
		    select(all_of(c(x, covar_terms, "fid"))) %>%
		    filter(complete.cases(.)) %>%
		    filter(is.finite(.data[[x]])) %>%
		    arrange(fid)

		dat_complete <- dat_complete %>%
			mutate(
				across(
					all_of(intersect(covar_terms, to_scale_covs)),
					~ as.numeric(scale(.x))
				)
			)

		dat_complete <- droplevels(as.data.frame(dat_complete))

		metabol_fomula <- as.formula(paste(x, "~", rhs_baseline))

		model_label_log <- paste("Baseline", x, sep = " / ")

		message("Fitting GEE: ", model_label_log)

		mod_baseline <- run_gee_timed(
			formula = metabol_fomula,
			data = dat_complete,
			id_col = "fid",
			family = gaussian,
			timeout_sec = 120,
			label = model_label_log
		)

		if (is.null(mod_baseline)){
			message("Baseline results for ", x, " set to NA due to model failure.")

			return(data.frame(
			        metabolite = x,
			        Adj_r_sq_baseline = NA_real_,
			        r_squared_baseline = NA_real_,
			        stringsAsFactors = FALSE
			    ))
			
		} 

		#R2 calculation is not the same as in lms, marginal R2 has been suggested for gee models

		#observed metabolite concentrations
		y <- dat_complete[[x]]

		#total sum of squares
		sst <- sum((y-mean(y))^2)

		#residual sum of squares
		rss <- sum((y-fitted(mod_baseline))^2)

		#residual-based marginal R2
		r2_baseline <- 1 - (rss/sst)

		#no equivalent to adjusted R2, leaving it as NA 
		data.frame(
			metabolite=x,
			Adj_r_sq_baseline= NA_real_,
			r_squared_baseline = r2_baseline,
			stringsAsFactors = FALSE
		)

	}))
}


# ---------------------------------------------------
# ----------------inlcude-PRS------------------------
# ---------------------------------------------------


fit_prs_lm <- function(prs_col, metabolite_names, data, covar_terms){

	rhs_prs <- paste(c(prs_col,covar_terms), collapse = " + ") 

	do.call(rbind, lapply(metabolite_names, function(x) {

		#select complete cases for respective PRS-model, remove infinite values that can come from log transformation
		dat_complete <- data %>%
			select(all_of(c(x, prs_col, covar_terms))) %>%
			filter(complete.cases(.)) %>% 
			filter(is.finite(.data[[x]]))

		#scale continuous and derived covariates
		dat_complete <- dat_complete %>%
			mutate(
				across(
					all_of(intersect(covar_terms, to_scale_covs)),
					~ as.numeric(scale(.x))
					)
				)

		dat_complete <- droplevels(as.data.frame(dat_complete))

		metabol_fomula <- as.formula(paste(x, "~", rhs_prs))

		model_label_log <- paste(prs_col, x, sep = " / ")

		message("Fitting LM: ", model_label_log)

		# PRS model: metabolite ~ PRS + covariates
		mod_prs <- tryCatch(
			lm(formula = metabol_fomula, data = dat_complete),
			error = function(e){
				message("lm failed for ", model_label_log, ": ", e$message)
				return(NULL)
			}
		)

		if (is.null(mod_prs)){

			message("PRS results for ", prs_col, " / ", x, " set to NA due to model failure.")

			return(data.frame(
			metabolite=x,
			Effect_PRS = NA_real_,
			P_value_PRS = NA_real_,
			SE_PRS = NA_real_,
			T_value_PRS = NA_real_,
			N = NA_integer_,
			Adj_r_sq_model=NA_real_,
			r_squared_model=NA_real_,
			Wald_value_PRS = NA_real_, 
			N_cluster = NA_integer_,
			Method= "LM",
			stringsAsFactors = FALSE
			))
		}

		s_prs <- summary(mod_prs)

		co <- s_prs$coefficients

		data.frame(
			metabolite=x,
			Effect_PRS = co[prs_col, "Estimate"],
			P_value_PRS = co[prs_col, "Pr(>|t|)"],
			SE_PRS = co[prs_col, "Std. Error"],
			T_value_PRS = co[prs_col, "t value"],
			N = nobs(mod_prs),

			Adj_r_sq_model=s_prs$adj.r.squared,
			r_squared_model=s_prs$r.squared,


			#not applicable in lm(), but output in gee()
			Wald_value_PRS = NA_real_, 
			N_cluster = NA_integer_,

			Method= "LM",
			stringsAsFactors = FALSE
		)
	}))
}



fit_prs_gee <- function(prs_col, metabolite_names, data, covar_terms){

	rhs_prs <- paste(c(prs_col,covar_terms), collapse = " + ") 

	do.call(rbind, lapply(metabolite_names, function(x) {

		#select complete cases for respective PRS-model, remove infinite values that can come from log transformation
		dat_complete <- data %>%
			select(all_of(c(x, prs_col, covar_terms, "fid"))) %>%
			filter(complete.cases(.)) %>% 
			filter(is.finite(.data[[x]])) %>%
			arrange(fid)

		#scale continuous and derived covariates
		dat_complete <- dat_complete %>%
			mutate(
				across(
					all_of(intersect(covar_terms, to_scale_covs)),
					~ as.numeric(scale(.x))
					)
				)

		dat_complete <- droplevels(as.data.frame(dat_complete))

		metabol_fomula <- as.formula(paste(x, "~", rhs_prs))

		model_label_log <- paste(prs_col, x, sep = " / ")

		message("Fitting GEE: ", model_label_log)

		# PRS model: metabolite ~ PRS + covariates
		mod_prs <- run_gee_timed(
			formula = metabol_fomula, 
			data = dat_complete,
			id_col = "fid",
			family = gaussian,
			timeout_sec = 120,
			label = model_label_log
			)


		if (is.null(mod_prs)){

			message("PRS results for ", prs_col, " / ", x, " set to NA due to model failure.")

		    return(data.frame(
		        metabolite = x,
		        Effect_PRS = NA_real_,
		        P_value_PRS = NA_real_,
		        SE_PRS = NA_real_,
		        T_value_PRS = NA_real_,
		        N = NA_integer_,
		        Adj_r_sq_model = NA_real_,
		        r_squared_model = NA_real_,
		        Wald_value_PRS = NA_real_,
		        N_cluster = NA_integer_,
		        Method = "GEE",
		        stringsAsFactors = FALSE
		    ))
		
		} 

		s_prs <- summary(mod_prs)
		co <- s_prs$coefficients

		#observed metabolite concentrations
		y <- dat_complete[[x]]

		#total sum of squares
		sst <- sum((y-mean(y))^2)

		#residual sum of squares
		rss <- sum((y-fitted(mod_prs))^2)

		#residual-based marginal R2
		r2_prs <- 1 - (rss/sst)

		data.frame(
            metabolite = x,
            Effect_PRS = co[prs_col, "Estimate"],
            P_value_PRS = co[prs_col, "Pr(>|W|)"],
            SE_PRS = co[prs_col, "Std.err"],
            T_value_PRS = NA_real_,

            N = nobs(mod_prs),

			Adj_r_sq_model= NA_real_,
			r_squared_model= r2_prs,


			#not applicable in lm(), but output in gee()
			Wald_value_PRS = co[prs_col, "Wald"], 
			N_cluster = length(unique(dat_complete$fid)),

			Method= "GEE",
			stringsAsFactors = FALSE
		)
	}))
}

run_prs_association <- function(data, metabolite_names, prs_map, covars, stratum_label){

	if (related == "Yes") {
		fit_baseline <- fit_baseline_gee
		fit_prs <- fit_prs_gee
	} else {
		fit_baseline <- fit_baseline_lm
		fit_prs <- fit_prs_lm
	}

	message("Running ", cohort, " / ", stratum_label, " / ", if (related == "Yes") "GEE" else "LM")

	baseline <- fit_baseline(metabolite_names, data, covars)

	n_baseline_na <- sum(is.na(baseline$r_squared_baseline))

	message("Baseline / ", stratum_label, " / Models with missing R2: ", n_baseline_na, " / ", length(metabolite_names))

	if (n_baseline_na > 0) {
		message("Affected baseline metabolites: ", paste(baseline$metabolite[is.na(baseline$r_squared_baseline)], collapse = ", "))
	}

	run_one_prs <- function(label, prs_col){

		prs_results <- fit_prs(prs_col, metabolite_names, data, covars) 

		n_prs_na <- sum(is.na(prs_results$Effect_PRS))

		message(label, " / ", stratum_label, " / Models with missing beta: ", n_prs_na, " / ", length(metabolite_names))

		if (n_prs_na > 0) {
			message("Affected PRS metabolites: ", paste(prs_results$metabolite[is.na(prs_results$Effect_PRS)], collapse = ", "))
		}

		prs_results %>%
			merge(baseline, by = "metabolite") %>%
			mutate(
				adj_r_squared_diff = Adj_r_sq_model - Adj_r_sq_baseline,
				r_squared_diff = r_squared_model - r_squared_baseline,
				PRS = label
			)
	}

	bind_rows(lapply(names(prs_map), function(lbl) {
		run_one_prs(lbl, prs_map[[lbl]])
	})) %>%
		mutate(
			logP = -log10(P_value_PRS),
			Cohort = cohort,
			Platform = platform,
			Model_label = model_label,
			Sex_stratum = stratum_label
		) 
}


# ---------------------------------------------------
# ------------------ RUN ----------------------------
# ---------------------------------------------------

#combined cohort
results_full <- run_prs_association(
	data=metabolite_meta_PRS,
	metabolite_names=metabolite_names,
	prs_map=prs_map,
	covars=all_covs,
    stratum_label = "Combined"
	)

fwrite(results_full, snakemake@output[["results"]], sep = "\t")


#run association for males only
results_male <- run_prs_association(
	data=metabolite_meta_PRS %>% filter(sex == "1"),
	metabolite_names=metabolite_names,
	prs_map=prs_map,
	covars=all_covs_no_sex,
	stratum_label = "Males"
	)

fwrite(results_male, snakemake@output[["results_male"]], sep = "\t") 

#run association for females only
results_female <- run_prs_association(
	data=metabolite_meta_PRS %>% filter(sex == "2"),
	metabolite_names=metabolite_names,
	prs_map=prs_map,
	covars=all_covs_no_sex,
	stratum_label = "Females"
	)

fwrite(results_female, snakemake@output[["results_female"]], sep = "\t") 
