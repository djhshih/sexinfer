library(Rcpp);
library(io);

sourceCpp("logsumexp.cpp");


# p(a_cj, d_cj | q_cj, rho)
# NOT a and d may be vectors (e.g. a_c = (a_{c1} ... a_{cJ}))
# q and rho must be scalar
lp_datum_given_q_rho <- function(a, d, q, rho) {
	fst <- log(2 * as.numeric(a == 0));

	if (a == 0) {
		if (d == 0) {
			z <- 0;
		} else {
			z <- d*log(1-q);
		}
	} else if (a == d) {
		z <- a*log(q);
	} else {
		z <- a*log(q) + (d-a)*log(1-q);
	}

	z0 <- -lfactorial(a) - lfactorial(d - a) + d*log(rho) - (d+1)*log(rho+1);

	snd <- z0 + lgamma(a+1) + lgamma(d-a+1) - log(d+1);
	trd <- z0 + z;

	logSumExp(c(fst, snd, trd))
}

genotype_label <- function(nchrx, nchry) {
	s <- rep("X", nchrx);
	if (nchry > 0) {
		s <- c(s, rep("Y", nchry));
	} else if (nchrx == 1) {
		s <- c(s, "O");		
	}
	paste(s, collapse="")
}

make_genotype <- function(nchrx, nchry) {
	if (nchrx == 1) {
		qx <- c(0, 1);
	} else if (nchrx == 2) {
		qx <- c(0, 1/nchrx, 1);
	} else if (nchrx == 3) {
		qx <- c(0, 1/nchrx, 2/nchrx, 1);
	}

	if (nchry == 0) {
		qy <- 0;
	} else if (nchry > 0) {
		# all duplicate chrY would be the same
		qy <- c(0, 1);
	}

	# make all genotype fractions on chrx equally probable; same for chry
	lpx <- rep(log(1/length(qx)), length(qx));
	lpy <- rep(log(1/length(qy)), length(qy));

	rhox <- nchrx / (nchrx + nchry);
	rhoy <- 1 - rhox;

	list(
		q = list(x=qx, y=qy),
		lp = list(x=lpx, y=lpy),
		m = list(x=nchrx, y=nchry),
		rho = list(x=rhox, y=rhoy)
	)
}


lp_data_given_genotype_simplified <- function(data, genotype) {
	ax <- data$ax;
	dx <- data$dx;
	ay <- data$ay;
	dy <- data$dy;

	lp.x <- sum(unlist(mapply(
	#lps.x <- unlist(mapply(
		function(axj, dxj) {
			lp.q.xj <- unlist(mapply(
				function(q, lp) {
					lp + lp_datum_given_q_rho(axj, dxj, q, genotype$rho$x)
				},
				genotype$q$x,
				genotype$lp$x
			));
			-log(4) + logSumExp(lp.q.xj)
		},
		ax,
		dx
	#));
	)));

	lp.y <- sum(unlist(mapply(
		function(ayj, dyj) {
			lp.q.yj<- unlist(mapply(
				function(q, lp) {
					lp + lp_datum_given_q_rho(ayj, dyj, q, genotype$rho$y)
				},
				genotype$q$y,
				genotype$lp$y
			));
			-log(4) + logSumExp(lp.q.yj)
		},
		ay,
		dy
	)));

	lp.x + lp.y
}

# log p(h , v, \hat{\theta})
# log p(q_{cj}, u_{cj}, w_{cj} , a_{cj}, d_{cj}, \hat{\theta})
# scalar: q, u, w
# scalar: a, d
lp_joint_hidden_cj_data_cj_given_theta <- function(k, u, w, a, d, theta, phi_c) {
	#stopifnot(length(a) == length(d));

	if (u == 0 && w == 0) {
		if(a == 0) {
			phi_c$log_pi[k] + log(theta$epsilon_b) + log(theta$epsilon_m)
		} else {
			-Inf
		}
	} else if (u == 1 && w == 0) {
		if (a == 0) {
			phi_c$log_pi[k] + log(1 - theta$epsilon_b) + log(theta$epsilon_m)
		} else {
			-Inf
		}
	} else if (u == 0 && w == 1) {
		dbinom(a, d, theta$psi_b, log=TRUE) +
			dpois(d, theta$lambda * phi_c$rho, log=TRUE) +
			phi_c$log_pi[k] +
			log(theta$epsilon_b) + log(1 - theta$epsilon_m)
	} else if (u == 1 && w == 1) {
		dbinom(a, d, phi_c$q[k], log=TRUE) +
			dpois(d, theta$lambda * phi_c$rho, log=TRUE) +
			phi_c$log_pi[k] +
			log(1 - theta$epsilon_b) + log(1 - theta$epsilon_m)
	} else {
		NA
	}
}


lp_data_given_genotype_em <- function(data, genotype) {
	ax <- data$ax;
	dx <- data$dx;
	ay <- data$ay;
	dy <- data$dy;

	# E-step

}

lp_joint_hidden_c_data_cj_given_theta <- function(h_c, a, d, theta, phi_c) {
	apply(h_c, 1,
		function(z) {
			lp_joint_hidden_cj_data_cj_given_theta(z[1], z[2], z[3], a, d, theta, phi_c)
		}
	)
}

# log p(h | v, \hat{\theta})
# log p(q_{cj}, u_{cj}, w_{cj} | a_{cj}, d_{cj}, \hat{\theta})
# data.frame: h contains all possible vlaues of q, u, w
# scalar: a, d
lp_hidden_c_given_data_cj_theta <- function(h_c, a, d, theta, phi_c) {
	lpj <- lp_joint_hidden_c_data_cj_given_theta(h_c, a, d, theta, phi_c);
	# integrate out hidden variables to obtain marginal p(v)
	# then normalize joint to get conditional p(h | v) = p(h, v) / p(v)
	lpj - logSumExp(lpj)
}

compute_Q <- function(v, h, theta, phi) {
	Qx <- mapply(
		function(a, d) {
			lp_hidden_c_given_data_cj_theta(h$x, a, d, theta, phi$x)
		},
		v$x$a,
		v$x$d
	);

	Qy <- mapply(
		function(a, d) {
			lp_hidden_c_given_data_cj_theta(h$y, a, d, theta, phi$y)
		},
		v$y$a,
		v$y$d
	);

	list(
		Qx=Qx,
		ls00x = apply(Qx[h$x$u == 0 & h$x$w == 0, , drop=FALSE], 2, logSumExp),
		ls10x = apply(Qx[h$x$u == 1 & h$x$w == 0, , drop=FALSE], 2, logSumExp),
		ls01x = apply(Qx[h$x$u == 0 & h$x$w == 1, , drop=FALSE], 2, logSumExp),
		ls11x = apply(Qx[h$x$u == 1 & h$x$w == 1, , drop=FALSE], 2, logSumExp),
		Qy=Qy,
		ls00y = apply(Qy[h$y$u == 0 & h$y$w == 0, , drop=FALSE], 2, logSumExp),
		ls10y = apply(Qy[h$y$u == 1 & h$y$w == 0, , drop=FALSE], 2, logSumExp),
		ls01y = apply(Qy[h$y$u == 0 & h$y$w == 1, , drop=FALSE], 2, logSumExp),
		ls11y = apply(Qy[h$y$u == 1 & h$y$w == 1, , drop=FALSE], 2, logSumExp)
	)
}

compute_F <- function(Q, v, h, theta, phi) {
	lpjx <- mapply(
		function(a, d) {
			lp_joint_hidden_c_data_cj_given_theta(h$x, a, d, theta, phi$x)
		},
		v$x$a,
		v$x$d
	);

	lpjy <- mapply(
		function(a, d) {
			lp_joint_hidden_c_data_cj_given_theta(h$y, a, d, theta, phi$y)
		},
		v$y$a,
		v$y$d
	);


	idx <- Q$Qx != -Inf;
	sx <- exp(Q$Qx[idx]) * (Q$Qx[idx] - lpjx[idx]);

	idx <- Q$Qy != -Inf;
	sy <- exp(Q$Qy[idx]) * (Q$Qy[idx] - lpjy[idx]);

	# cannot work in log space, since sx and sy can be negative

	-lp_theta(theta) + sum(c(sx, sy))
}


theta <- list(
	epsilon_b = 0.0001,
	epsilon_m = 0.0001,
	psi_b = 0.2,
	lambda = 10
);


js <- 1:20;
v <- list(
	x = list(a=data$ax[js], d=data$dx[js]),
	y = list(a=data$ay[js], d=data$dy[js])
);

lp.grid.xx <- lp_data_given_genotype_grid(data, genotypes$XX);
#lp_data_given_genotype_grid(data, genotypes$XY);

lp.lambda <- summarize(group_by(lp.grid.xx$grid, lambda), lp=logsumexp(ljps))
plot(lp ~ lambda, lp.lambda, type="l");

lp.epsilon_b <- summarize(group_by(lp.grid.xx$grid, epsilon_b), lp=logsumexp(ljps))
plot(lp ~ epsilon_b, lp.epsilon_b, type="l");

lp.epsilon_m <- summarize(group_by(lp.grid.xx$grid, epsilon_m), lp=logsumexp(ljps))
plot(lp ~ epsilon_m, lp.epsilon_m, type="l");

lp.psi_b <- summarize(group_by(lp.grid.xx$grid, psi_b), lp=logsumexp(ljps))
plot(lp ~ psi_b, lp.psi_b, type="l");


lp_data_given_genotype_grid <- function(data, genotype) {

	# when max(js) gets too big, all log probabilities go to -Inf
	js <- 1:10;
	v <- list(
		x = list(a=data$ax[js], d=data$dx[js]),
		y = list(a=data$ay[js], d=data$dy[js])
	);

	phix <- list(
		q = genotype$q$x,
		log_pi = genotype$lp$x,
		rho = genotype$rho$x
	);

	phiy <- list(
		q = genotype$q$y,
		log_pi = genotype$lp$y,
		rho = genotype$rho$y
	);

	phi <- list(x=phix, y=phiy);

	#hy <- expand.grid(1:length(genotype$q$y), u=0:1, w=0.1);
	#hx <- expand.grid(1:length(genotype$q$x), u=0:1, w=0:1);
	#h <- list(x=hx, y=hy);

	theta_values <- expand.grid(
		epsilon_b = seq(0.1, 0.9, 0.1),
		epsilon_m = seq(0.1, 0.9, 0.1),
		psi_b = seq(0.1, 0.9, 0.1),
		lambda = seq(1, 201, 10)
	);

	# log joint probabilities of data and theta
	ljps <- apply(theta_values, 1,
		function(z) {
			theta <- list(
				epsilon_b = z[1], epsilon_m = z[2], psi_b = z[3], lambda = z[4]);
			lp_joint_data_theta(v, theta, phi)
		}
	);

	list(
		lp = logsumexp(ljps),
		grid = cbind(theta_values, ljps)
	)
}

# scalar: a, d, q
lp_a_d_given_q_theta <- function(a, d, q, theta, phi) {
	if (a == 0) {
		fst <- logsumexp(c(
			log(theta$epsilon_b) + log(theta$epsilon_m),
			log(1 - theta$epsilon_b) + log(theta$epsilon_m)
		));
	} else {
		fst <- -Inf;
	}

	snd <- dpois(d, theta$lambda * phi$rho, log=TRUE) +
		log(1 - theta$epsilon_m) +
		logsumexp(c(
			dbinom(a, d, theta$psi_b, log=TRUE) + log(theta$epsilon_b),
			dbinom(a, d, q, log=TRUE) + log(1 - theta$epsilon_b)
		));
	
	logsumexp(c(fst, snd))
}

lp_data_given_theta <- function(v, theta, phi) {
	fx <- mapply(
		function(a, d) {
			logsumexp(mapply(
				function(q, log_pi) {
					log_pi + lp_a_d_given_q_theta(a, d, q, theta, phi$x)
				},
				phi$x$q,
				phi$x$log_pi
			))
		},
		v$x$a,
		v$x$d
	);

	fy <- mapply(
		function(a, d) {
			logsumexp(mapply(
				function(q, log_pi) {
					log_pi + lp_a_d_given_q_theta(a, d, q, theta, phi$y)
				},
				phi$y$q,
				phi$y$log_pi
			))
		},
		v$y$a,
		v$y$d
	);

	sum(c(fx, fy))
}

lp_theta <- function(theta) {
	# log priors
	# log(1) + log(1) + log(1) +
	-theta$lambda
}

lp_joint_data_theta <- function(v, theta, phi) {
	lp_theta(theta) + lp_data_given_theta(v, theta, phi)
}



phix <- list(
	q = c(0, 0.5, 1),
	log_pi = log(rep(1/3, 3)),
	rho = 1
);

phiy <- list(
	q = c(0),
	log_pi = 0,
	rho = 0
);

phi <- list(x=phix, y=phiy);

hx <- expand.grid(k=1:3, u=0:1, w=0:1);
hy <- expand.grid(k=1, u=0:1, w=0:1);
h <- list(x=hx, y=hy);

Q <- compute_Q(v, h, theta, phi);

# FIXME
gradient_psi_b <- function(psi_b_values, Q, v, h, theta, phi) {
	# minimize d F(Q,P) / d \hat{\theta}
	unlist(lapply(psi_b_values,
		function(psi_b) {
			# piece-wise function
			gx <- t(Q$Qx[h$x$u == 0 & h$x$w == 1, ]) +
				log(v$x$a/psi_b + (v$x$d - v$x$a)/(1 - psi_b));
			gy <- t(Q$Qy[h$y$u == 0 & h$y$w == 1, ]) +
				log(v$y$a/psi_b + (v$y$d - v$y$a)/(1 - psi_b));

			# prior is constant (deriviative is 0)
			0 - logsumexp(c(gx, gy))
		}
	))
}

psi_b_s <- seq(0.01, 0.99, 0.01);
g_psi_b <- gradient_psi_b(psi_b_s, Q, v, h, theta, phi);
plot(psi_b_s, g_psi_b, type="l");
abline(h=0, col="red")

gradient_epsilon_m <- function(epsilon_m_values, Q, v, h, theta, phi) {
	# minimize d F(Q,P) / d \hat{\theta}
	unlist(lapply(epsilon_m_values,
		function(epsilon_m) {
			# piece-wise function
			gx <- log(ifelse(h$x$w == 0, 1/epsilon_m, 1/(1 - epsilon_m)));
			gy <- log(ifelse(h$y$w == 0, 1/epsilon_m, 1/(1 - epsilon_m)));

			# prior is constant (deriviative is 0)
			0 - exp(logSumExp( c(Q$Qx + gx, Q$Qy + gy) ))
		}
	))
}

epsilon_m_s <- seq(0.01, 0.99, 0.01);
g_epsilon_m <- gradient_epsilon_m(epsilon_m_s, Q, v, h, theta, phi);
plot(epsilon_m_s, g_epsilon_m, type="l");
abline(h=0, col="red")

# FIXME
gradient_epsilon_b <- function(epsilon_b_values, Q, v, h, theta, phi) {
	# minimize d F(Q,P) / d \hat{\theta}
	unlist(lapply(epsilon_b_values,
		function(epsilon_b) {
			# piece-wise function
			gx <- log(ifelse(h$x$u == 0, 1/epsilon_b, 1/(1 - epsilon_b)));
			gy <- log(ifelse(h$y$u == 0, 1/epsilon_b, 1/(1 - epsilon_b)));

			# prior is constant (deriviative is 0)
			0 - exp(logSumExp( c(Q$Qx + gx, Q$Qy + gy) ))
		}
	))
}

epsilon_b_s <- seq(0.01, 0.99, 0.01);
g_epsilon_b <- gradient_epsilon_b(epsilon_b_s, Q, v, h, theta, phi);
plot(epsilon_b_s, g_epsilon_b, type="l");
abline(h=0, col="red")

gradient_lambda <- function(lambda_values, Q, v, h, theta, phi) {
	# minimize d F(Q,P) / d \hat{\theta}
	unlist(lapply(lambda_values,
		function(lambda) {
			# piece-wise function
			# cannot work in log space because expression can be negative
			gx <- exp(t(Q$Qx[h$x$w == 1, ])) * (v$x$d/lambda - phi$x$rho);
			gy <- exp(t(Q$Qy[h$y$w == 1, ])) * (v$y$d/lambda - phi$y$rho);

			1 - sum(c(gx, gy))
		}
	))
}

lambda_s <- seq(20, 80, 0.5);
g_lambda <- gradient_lambda(lambda_s, Q, v, h, theta, phi);
plot(lambda_s, g_lambda, type="l");
abline(h=0, col="red")
cbind(lambda_s, g_lambda)

compute_F(Q, v, h, theta, phi)
compute_F(Q, v, h, within(theta, { lambda <- 52.87945 }), phi)
compute_F(Q, v, h, within(theta, { lambda <- .Machine$double.eps }), phi)

compute_F(Q, v, h, theta, phi)
compute_F(Q, v, h, within(theta, { epsilon_b <- .Machine$double.eps }), phi)
compute_F(Q, v, h, within(theta, { epsilon_b <- 1 - .Machine$double.eps }), phi)

compute_F(Q, v, h, theta, phi)
compute_F(Q, v, h, within(theta, { epsilon_m <- .Machine$double.eps }), phi)
compute_F(Q, v, h, within(theta, { epsilon_m <- 1 - .Machine$double.eps }), phi)

compute_F(Q, v, h, theta, phi)
compute_F(Q, v, h, within(theta, { psi_b <- .Machine$double.eps }), phi)
compute_F(Q, v, h, within(theta, { psi_b <- 1 - .Machine$double.eps }), phi)

# The extreme point identified by setting the first derivative to
# zero can be a minimum or a maximum.
# We are interested in finding the minimum.
# If we know that the identified extreme point is a minimum
# and we know that no extreme point exists within a domain,
# then the function is monotonic within the domain.
# If the minimum occurs to left of the domain lower bound,
# then the monotonicity of the function within the domain implies that
# the constrained minimum occurs at the domain lower bound.
# If the maximum occurs to the right of the domain upper bound,
# then the monotonicity of the function within the domain implies that
# the constrained minimum occurs at the domain upper bound.
# However, this lemma cannot be applied when we don't know whether the
# extreme point (at which the first derivative is zero) is a minimum.
# In fact, the current implementation of the function does not allow
# evaluation outside the domain bound.
# Therefore, it is probably more efficient to simply check the boundaries.

argmin_theta_at_bounds__F <- function(theta.lb, theta.ub, Q, v, h, phi) {
	F.lb <- compute_F(Q, v, h, theta.lb, phi);
	F.ub <- compute_F(Q, v, h, theta.ub, phi);
	if (F.lb < F.ub) {
		theta.lb
	} else {
		theta.ub
	}
}

argmin_psi_b__F <- function(Q, v, h, theta, phi) {
	# cannot work in log space, since 2 * a_{cj} - d_{cj} may be negative
	psi_b <- (sum(v$x$a * exp(Q$ls01x)) + sum(v$y$a * exp(Q$ls01y))) / 
		(sum((2*v$x$a - v$x$d) * exp(Q$ls01x)) + sum((2*v$y$a - v$y$d) * exp(Q$ls01y)));

	lb <- .Machine$double.eps;
	ub <- 1 - .Machine$double.eps;
	if (psi_b < lb || psi_b > ub) {
		# extreme point is outside the domain: check boundaries
		theta.lb <- within(theta, {psi_b <- lb});
		theta.ub <- within(theta, {psi_b <- ub});
		psi_b <- argmin_theta_at_bounds__F(
			within(theta, {psi_b <- lb}), within(theta, {psi_b <- ub}),
			Q, v, h, phi
			)$psi_b;
	}

	psi_b
}

argmin_epsilon_b__F <- function(Q, v, h, theta, phi) {

	log_s00_s01 <- with(Q, logSumExp(c(ls00x, ls00y, ls01x, ls01y)));
	log_s10_s11 <- with(Q, logSumExp(c(ls10x, ls10y, ls11x, ls11y)));

	epsilon_b <-  exp(log_s00_s01) / (exp(log_s00_s01) - exp(log_s10_s11));

	lb <- .Machine$double.eps;
	ub <- 1 - .Machine$double.eps;
	if (epsilon_b < lb || epsilon_b > ub) {
		# extreme point is outside the domain: check boundaries
		theta.lb <- within(theta, {epsilon_b <- lb});
		theta.ub <- within(theta, {epsilon_b <- ub});
		epsilon_b <- argmin_theta_at_bounds__F(
			within(theta, {epsilon_b <- lb}), within(theta, {epsilon_b <- ub}),
			Q, v, h, phi
			)$epsilon_b;
	}

	epsilon_b
}


argmin_epsilon_m__F <- function(Q, v, h, theta, phi) {
	log_s00_s10 <- with(Q, logSumExp(c(ls00x, ls00y, ls10x, ls10y)));
	log_s01_s11 <- with(Q, logSumExp(c(ls01x, ls01y, ls11x, ls11y)));

	epsilon_m <- exp(log_s00_s10) / (exp(log_s00_s10) - exp(log_s01_s11));

	lb <- .Machine$double.eps;
	ub <- 1 - .Machine$double.eps;
	if (epsilon_m < lb || epsilon_m > ub) {
		# extreme point is outside the domain: check boundaries
		theta.lb <- within(theta, {epsilon_m <- lb});
		theta.ub <- within(theta, {epsilon_m <- ub});
		epsilon_m <- argmin_theta_at_bounds__F(
			within(theta, {epsilon_m <- lb}), within(theta, {epsilon_m <- ub}),
			Q, v, h, phi
			)$epsilon_m;
	}

	epsilon_m
}

argmin_lambda__F <- function(Q, v) {

	lambda <- exp(
		logSumExp(
			c(log(v$x$d) + Q$ls01x, log(v$x$d) + Q$ls11x,
				log(v$y$d) + Q$ls01y, log(v$y$d) + Q$ls11y)
		) - 
		logSumExp(
			c(log(1),
				log(phi$x$rho) + Q$ls01x, log(phi$x$rho) + Q$ls11x,
				log(phi$y$rho) + Q$ls01y, log(phi$y$rho) + Q$ls11y)
		)
	);

#	lambda <-
#		sum(
#			c(v$x$d * exp(Q$ls01x), v$x$d * exp(Q$ls11x),
#				v$y$d * exp(Q$ls01y), v$y$d * exp(Q$ls11y))
#		) /
#		sum(
#			c(1,
#				phi$x$rho * exp(Q$ls01x), phi$x$rho * exp(Q$ls11x),
#				phi$y$rho * exp(Q$ls01y), phi$y$rho * exp(Q$ls11y))
#		);

	# above expression guarantees that lambda >= 0:
	# ensure that lambda != 0
	if (lambda <= 0) {
		lambda <- .Machine$double.eps;
	}

	lambda
}



xs <- qread("ice-normals_dp4-x-y.rds");
# NOTE: loci with zero reads were pre-filtered out!

x <- xs[[3]];
idx.x <- x$chromosome == "X";
idx.y <- x$chromosome == "Y";
data <- list(
	ax = x$dp_alt[idx.x],
	dx = x$dp[idx.x],
	ay = x$dp_alt[idx.y],
	dy = x$dp[idx.y]
);


genotypes.df <- qread("sex-chrom-genotypes.tsv");

make_genotypes <- function(nchrx, nchry, lfreq) {
	gs <- mapply(
		function(x, y, f) {
			g <- make_genotype(x, y);
			g$lfreq <- f
			g
		},
		nchrx, nchry, lfreq,
		SIMPLIFY=FALSE
	);
	names(gs) <- unlist(mapply(genotype_label, nchrx, nchry));

	gs
}

genotypes <- with(genotypes.df, make_genotypes(nchrx, nchry, log10_freq));

infer_sex <- function(data, genotypes) {
	ljoint <- unlist(lapply(genotypes,
		function(g) {
			# log(p(genotype)) + log(p(data|genotype))
			g$lfreq + lp_data_given_genotype(data, g)
		}
	));

	posterior <- exp(ljoint - logSumExp(ljoint));

	idx <- grepl("Y", names(genotypes));
	sex.posterior <- c(
		male = sum(posterior[idx]),
		female = sum(posterior[!idx])
	);

	list(
		posterior = posterior,
		joint = ljoint,
		sex.posterior = sex.posterior
	)
}

z <- infer_sex(data, genotypes);

