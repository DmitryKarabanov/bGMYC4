\name{bgmyc.lik_fast}
\alias{bgmyc.lik_fast}
\title{Fast Profile GMYC Log-Likelihood (Opt-In)}
\usage{
bgmyc.lik_fast(params, data)
}
\arguments{
\item{params}{Numeric vector \code{c(py, pc, t)}.}
\item{data}{Output of \code{\link{bgmyc.dataprep}()}, as passed by the sampler.}
}
\value{
Log-likelihood (scalar); \code{-Inf} for invalid states.
}
\description{
A drop-in alternative for the \code{likelihood} argument of
\code{\link{bgmyc.gibbs}()}, \code{\link{bgmyc.singlephy}()},
\code{\link{bgmyc.multiphylo}()} and \code{\link{bgmyc.chains}()}.
Returns the same profile log-likelihood as \code{\link{bgmyc.lik}()} without
materialising the matrix of powered lineage counts.
}
\details{
Powers are taken only over the distinct values of the coalescent block; column
sums of the powered block come from a single BLAS call on a precomputed table of
value counts, and the Yule row is handled separately. Tables are built lazily on
first visit to a threshold and cached by \code{\link{bgmyc.gibbs}()}.

Falls back to \code{\link{bgmyc.lik}()} bit-for-bit when no cache is present, when
the threshold has no multi-tip species, and when the value alphabet is large
relative to the number of species.

The reformulation changes the summation order: sampled parameters, acceptance
rates and conspecificity matrices were bit-identical in validation runs, while the
log-posterior column differed by at most \code{4.6e-13}. The default likelihood is
unchanged; this function is opt-in.
}
\examples{
data(east10)
res <- bgmyc.singlephy(east10[[1]], mcmc = 200, burnin = 20, thinning = 10,
                       likelihood = bgmyc.lik_fast)
}
\seealso{
\code{\link{bgmyc.lik}()}
}
