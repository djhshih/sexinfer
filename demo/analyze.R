library(io);
library(dplyr);
library(ggplot2);

xs <- qread("genotypes_dp4-x-y.rds");
samples <- names(xs);

pheno <- NULL;

out.fname <- filename("sample-info");

genotypes <- qread("../sex-chrom-genotypes.tsv");
# convert log10 to natural log
log_freq <- with(genotypes, log10_freq / log10(exp(1)));
# normalize frequency to sum to 1
genotypes$freq_log <- log_freq - log(sum(exp(log_freq)));


sex_stats <- function(x) {
	d <- transmute(x,
		chromosome,
		vaf = dp_alt/(dp_ref + dp_alt)
	);

	prop.het <- with(d, sum(chromosome == "X" & vaf > 0.3 & vaf < 0.7, na.rm=TRUE) / nrow(d));

	#par(mfrow=c(2,1));
	#with(filter(d, chromosome == "X"), hist(vaf, breaks=100, ylim=c(0, 300)));
	#with(filter(d, chromosome == "Y"), hist(vaf, breaks=100));

	# Using reads per reported SNV locus is prettier graphically 
	# but less discriminative
	#mx <- mean(filter(x, chromosome == "X")$dp);
	#my <- mean(filter(x, chromosome == "Y")$dp);

	# Most SNP loci are on chrX and few SNP loci on chrY:
	# this causes heavy skew
	mx <- sum(filter(x, chromosome == "X")$dp);
	my <- sum(filter(x, chromosome == "Y")$dp);
	prop.chrX <- mx / (mx + my);

	c(prop_chrx_het=prop.het, prop_chrx=prop.chrX)
}

logit <- function(x) {
	log(x) - log(1 - x)
}

nloci <- unlist(lapply(xs, nrow));
valid <- nloci >= 100;

sex.stats <- unlist(lapply(xs, sex_stats));

sex.stats.mat <- matrix(unlist(sex.stats), ncol=2, byrow=TRUE, dimnames=list(samples, c("prop_chrx_het", "prop_chrx")));
lsex.stats.mat <- logit(sex.stats.mat);

# NB The cohort cannot be skewed too heavilty toward one sex
km <- kmeans(lsex.stats.mat[valid, ], 2);

if (km$centers[1, "prop_chrx_het"] > km$centers[2, "prop_chrx_het"] &&
		km$centers[1, "prop_chrx"] > km$centers[2, "prop_chrx"]) {
	centers.sex <- c("XX", "XY");
} else if (km$centers[1, "prop_chrx_het"] < km$centers[2, "prop_chrx_het"] &&
		km$centers[1, "prop_chrx"] < km$centers[2, "prop_chrx"]) {
	centers.sex <- c("XY", "XX");
} else {
	stop("Cluster centers are ambiguous: cannot determine sex genotype");
}

sex.df <- data.frame(
	sample_id = rownames(sex.stats.mat),
	sex.stats.mat,
	nloci = nloci,
	predicted_sex = factor("Indeterminate", levels=c(centers.sex, "Indeterminate"))
);

# TODO  Do something more robust here
if (all(lsex.stats.mat[valid, "prop_chrx_het"] > -6) & all(lsex.stats.mat[valid, "prop_chrx"] > 7)) {
	# all samples are female
	sex.df$predicted_sex[valid] <- "XX";
} else {
	sex.df$predicted_sex[valid] <- factor(km$cluster, labels=c(centers.sex));
}


# remove predictions in ambiguous regions
idx <- with(sex.df,
	(prop_chrx_het < 0.003 & prop_chrx > 0.9985) |
	(prop_chrx_het > 0.003 & prop_chrx < 0.9985)
);
sex.df$predicted_sex[idx] = "Indeterminate";

qdraw(
	ggplot(sex.df,
			aes(
				x=prop_chrx_het, y=prop_chrx, 
				fill = predicted_sex,
				colour = nloci < 100
			)
		) + 
		scale_fill_manual(values=c("orangered", "royalblue", "grey30")) +
		scale_colour_manual(values=c("grey30", "green2")) +
		geom_point(stroke=1, shape=21, alpha=0.5) +
		theme_minimal()
	,
	file = tag(out.fname, tag="stats-plot", ext="pdf"),
	width=6
);

qdraw(
	ggplot(sex.df,
			aes(
				x=logit(prop_chrx_het), y=logit(prop_chrx),
				fill = predicted_sex,
				colour = nloci < 100
			)
		) + 
		scale_fill_manual(values=c("orangered", "royalblue", "grey30")) +
		scale_colour_manual(values=c("grey30", "green2")) +
		geom_point(stroke=1, shape=21, alpha=0.5) +
		theme_minimal()
	,
	file = tag(out.fname, tag=c("stats-plot", "logit"), ext="pdf"),
	width=6
);

qwrite(sex.df, insert(out.fname, tag="sex-stats", ext="tsv"));
qwrite(dplyr::select(sex.df, sample_id, sex=predicted_sex), insert(out.fname, tag="sex", ext="tsv"));

