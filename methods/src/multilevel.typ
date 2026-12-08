#import "@preview/ilm:2.1.1": *

#show link: set text(fill: blue)

#set text(lang: "en")

#set math.equation(numbering: "1", supplement: none)

#show: ilm.with(
  title: [Multilevel Regression],
  authors: "Kerby Shedden",
  figure-index: (enabled: true),
  table-index: (enabled: true),
  listing-index: (enabled: true),
  chapter-pagebreak: false
)


= Multilevel regression

Regression analysis aims to understand the conditional distribution of a scalar response $y$ in relation to explanatory variables $x in RR^p$. The conditional mean $E[y | x]$ is an important feature of this conditional distribution, but in many cases we may also be interested in the conditional variances $"Var"[y | x]$ and the conditional covariances $"Cov"[y, y' | x, x']$. Multilevel regression is a framework for regression analysis that is especially useful if we have covariances between observations, and want to model the covariances using shared latent random variables known as _random effects_.

== Multilevel regression to accommodate non-independence

Formally, the data are statistically (conditionally) dependent if the joint pdf does not factor as the product of marginal pdf's, i.e.

$
P(y_1, ..., y_n | x_1, ..., x_n) != product_(i=1)^n P(y_i | x_i).
$

Conditional covariances often arise due to the way that the data were collected. Next we discuss two approaches to data collection that usually give rise to non-independent data -- clustered observation and longitudinal observation.

Clustered observation arises when the data are collected in groups such that the observations within one group tend to be more similar than observations made in different groups.  This gives rise to an
#link("https://en.wikipedia.org/wiki/intraclass_correlation")[intraclass correlation] between two observations made on the same group. For example, suppose that we randomly sample communities, and then within each community we randomly sample 100 people and obtain their incomes. Since two people in a community tend to have similar incomes, any two observations made in the same community will be correlated.

Longitudinal observation arises when the same unit, or individual, is observed repeatedly over time.  Suppose we collect the income from each person every year over multiple years. These data are clustered in the sense that two observations of the same person will tend to be more similar than observations made on different people.  But in addition to being clustered, repeated measures of the same person's income in consecutive or closely-spaced years are likely to be more similar than the income values for the same person measured further apart in time. Data collected in this way are called _longitudinal data_, and such data usually exhibit _serial dependence_.  This resembles the type of dependence seen in time series, except that here we typically have short sequences on many units instead of one long sequence.  These data are also known as #link("https://en.wikipedia.org/wiki/Panel_data")[panel data].

Generically, we can refer to a collection of repeated measures that may be statistically dependent as a _block_. If we have a clustered sample, then each cluster is an unordered block. If we have longitudinal data, then each person provides an ordered block.

== Multilevel regression to accommodate heterogeneity

Another use-case for multilevel regression is when we have data that would naturally be described by a large number of parameters, but we wish to avoid fitting a high dimensional, highly parameterized model. Suppose we have many blocks of observations, and let $y_(i j)$ denote the $j^"th"$ observation within the $i^"th"$ block. Suppose also that there is a regression relationship of the form

$
E[y_(i j) | x_(i j)] = alpha + beta' x_(i j) + alpha_i + beta'_i x_(i j).
$

That is, we model the expected value of the response $y_(i j)$ as a linear function of the covariates $x_(i j)$, but we allow each block to have its own intercept $alpha_i$ and its own coefficient vector $beta_i$. If we assume additive errors, the full model can be written as

$
y_(i j) = alpha + beta' x_(i j) + alpha_i + beta'_i x_(i j) + epsilon_(i j)
$

In a "fixed effects" approach, the $alpha_i$ and $beta_i$ would be treated as parameters to be fit, e.g. by least squares or using a GLM. Such a model could have thousands of parameters. In addition to computational challenges, it may be quite difficult to demonstrate that the estimates lie close to their true values due to the #link("https://arxiv.org/pdf/1301.6278")[Neyman-Scott paradox]. On the other hand, it may be untenable to require all the $alpha_i$ and/or all the $beta_i$ to take on a common value.

Multilevel regression circumvents these difficulties by treating the $alpha_i$ and $beta_i$ as random effects. This means that we take $(alpha_i, beta_i)$ for $i=1, ..., m$ (where $m$ is the number of blocks or groups) to be independent and identically distributed (iid) draws from a distribution with mean zero, and covariance $Psi$ to be estimated from the data. The requirement that the mean is zero is simply for the model to be identified, since we always include an intercept ($alpha$) and non-random coefficient vector for $x$ ($beta$) in the model as "fixed effects".  The distribution of random effects is in practice often taken to be Gaussian, but the sensitivity of the results to this specification may not be strong.

When estimating such a model, we marginalize out the random effects, leaving a model that only includes low-dimensional fixed effects $alpha$ and $beta$, which do not depend on $i$, and the "structural variance parameters" $Psi$ and $sigma^2$ where $sigma^2$ is the residual variance. These parameters can be estimated using maximum likelihood techniques, and inference can be carried out using techniques based on the Fisher information matrix.

Note that although multilevel regression models are relatively parsimonious in terms of parameters, their likelihoods can be difficult to maximize. A great deal of effort has been put into developing software tools like lme4 in R to fit such models to large datasets. Estimation and inference for linear mixed effects models is largely a solved problem, but the analagous methods for fitting generalized linear mixed effects models (known as glmer or glimmix) remain a challenge and issues often arise when fitting such models in practice.

= A single level of blocking

Here we study in more detail the simplest multilevel model, which has a single level of blocking with a random intercept for each block.  Let $y_(i j)$ denote the $j^"th"$ repeated measure for the $i^"th"$ block.  We may choose to proceed by introducing a _random intercept_, which is a random variable $alpha_i$ that arises in the following model:

$
y_(i j) = alpha + beta' x_(i j) + alpha_i + epsilon_(i j).
$

In this model, $i=1, ... n$ indexes blocks and $j=1, ..., n_i$ indexes observations within block $i$ ($n_i$ is the size of block $i$).

The _mean structure_ (or _marginal mean structure_ for emphasis) is parameterized through the linear predictor

$
beta' x_(i j) = beta_1 x_(i j 1) + dots.h.c beta_p x_(i j p).
$

This linear predictor is exactly the same as would be present in a conventional linear model.

The random intercepts $alpha_i$ are a collection of independent and identically distributed (IID) random variables assumed to follow a distribution with mean zero and variance $tau^2$. Finally, we have _unexplained variation_ specific to each observation that is represented through the random variables $epsilon_(i j)$, which are iid random variables with mean zero and variance $sigma^2$ that are independent of the $alpha_i$.

We can now study the marginal moments of this multilevel model. The marginal mean is

$
E[y_(i j) | x_(i j)] = alpha + beta' x_(i j),
$

since the random effects $alpha_i$ and the unexplained "errors" $epsilon_(i j)$ all have mean zero.

The marginal variance is

$
"Var"[y_(i j) | x_(i j)] = "Var"(alpha_i) + "Var"(epsilon_(i j)) = tau^2 + sigma^2.
$

Note that

$
"Var"[alpha_i + epsilon_(i j)] = "Var"(alpha_i) + "Var"(epsilon_(i j))
$

since $alpha_i$ and $epsilon_(i j)$ are taken to be independent.

The marginal covariance between two observations in the same block is

$
"Cov"[y_(i j), y_(i j') | x_(i j), x_(i j')] = "Cov"[alpha_i + epsilon_(i j), alpha_i + epsilon_(i j')] = tau^2.
$

Further, the marginal correlation between two observations in the same block is $frac(tau^2, (tau^2 + sigma^2), style: "horizontal")$, which is also known as the _intra-class correlation_, or ICC.

Two observations in different blocks are independent so the covariance and
correlation between them is zero.

It is important to note that the random effects $alpha_i$ are neither data (which must be observed) nor are they parameters which are unknown values to be estimated based on the data (e.g. using maximum likelihood). Instead, the random effects are "latent variables" that are not observed and are integrated out of the model before estimating the parameters using a procedure such as maximum likelihood estimation.

The parameters of the model discussed above are $alpha$, $beta$, $tau^2$, and $sigma^2$. All of these parameters are estimated jointly, usually via maximum likelihood estimation (MLE) or the closely-related restricted maximum likelihood estimation (REML) which we will not define here.

= More complex random effects specifications

The single level random intercepts model is arguably the simplest type of random effects specification.  More complex data may require us to introduce more complex forms of random effects to capture the dependence and heterogeneity in the data.  Here we consider deeper levels of _nested_ and _crossed_ random effects, and _random slopes_.

== Nested random effects

The following _variance components model_ has two levels of nested random effects:

$
y_(i j k) = mu + alpha_i + beta_(i j) + epsilon_(i j k).
$

A model like this might be used if we have two levels of cluster sampling.  A typical situation would be if we sample schools ($i$), classrooms within schools ($j$) and students within classrooms ($k$).  The grand mean is a fixed parameter $mu$, the $alpha_i$ are iid and random with mean zero and variance $tau_alpha^2$, the $beta_(i j)$ are iid and random with mean zero and variance $tau_beta^2$, and the "errors" $epsilon_(i j k)$ are iid and random with mean zero and variance $sigma^2$.  The parameters of the model are $mu$, $tau_alpha^2$, $tau_beta^2$, and $sigma^2$.

A property of nested data is that they can be partitioned into independent blocks.  Any two values $y_(i j k)$ and $y_(i' j' k')$ are independent as long as $i != i'$.  The covariance between two observations depends on how many levels they share:

$
"Cov"[y_(i j k), y_(i' j' k')] = tau_alpha^2 dot.c bb(1)_(i = i') + tau_beta^2 dot.c bb(1)_(i=i', j=j').
$

In working with this type of nested data, it is important to keep in mind that the index $j$ retains no meaning between blocks.  That is, we cannot compare $j$ to $j'$ unless we know that $i = i'$.

== Crossed random effects

_Crossed_ random effects arise when random effects combine additively in a way that cannot be decomposed into independent blocks.  The classical two-way random effects model is

$
y_(i j k) = mu + alpha_i + beta_j + epsilon_(i j k),
$

where the $mu$ is a fixed intercept, the $alpha_i$ are iid with mean zero and variance $tau_alpha^2$, the $beta_j$ are iid with mean zero and variance $tau_beta^2$, and the $epsilon_(i j k)$ are iid with mean zero and variance $sigma^2$.  Although this model only has four parameters ($mu$, $tau_alpha^2$, $tau_beta^2$, and $sigma^2$), it is difficult to fit using maximum likelihood methods since the likelihood may involve working with large matrices.  An important advance making this analysis more computationally tractable was the discovery of algorithms for obtaining the Cholesky factorization of sparse matrices.

Alternative approaches for estimation of crossed random effects models have been proposed, including a #link("https://arxiv.org/abs/1610.08088")[method of moments] approach.  Another alternative approach is the #link("https://en.wikipedia.org/wiki/MINQUE")[MINQUE] (minimum quadratic norm unbiased estimation) approach of C.R. Rao.

== Random slopes

Now consider a certain explanatory variable, say $x_1$. The "fixed" slope for $x_1$ is $beta_1$, meaning that the average response differs by $beta_1$ units for two observations that differ by one unit in $x_1$ and are identical in all other covariates. However it may be that this variable operates differently in different blocks. That is, there may be a slope $beta_i$ specifically for block $i$, leading to the following model:

$
y_(i j) = beta' x_(i j) + alpha_i + beta_i x_(1 i j) + epsilon_(i j).
$

Here we view $beta_i$ as a latent random variable with mean zero and variance $tau_1^2$, and as above $alpha_i$ is random with mean zero and variance $tau^2$.

Random slopes are a way to capture _heterogeneous treatment effects_, a situation where the association between a covariate $x$ and the outcome $y$ differs based on the group $b$.


= Alternatives to multilevel regression

Random effects models are not the only way to accommodate dependence in a regression analysis. Some alternatives are:

- _Robust inference_ -- this involves fitting a regression model ignoring any dependence induced by the sampling design (e.g. longitudinal or cluster-wise dependence) and then adjusting the standard errors or test statistics to account for the dependence. For example, suppose we use OLS when the data are dependent, yielding an estimate $caron(beta)$. It can be shown that if the mean structure is linear, $caron(beta)$ is a valid estimates of $beta$ (in the sense of being unbiased and consistent under weak nondegeneracy conditions). However the standard errors and test statistics obtained by OLS are not correct when dependence is present. A procedure known as "robust inference", "Huber-White inference", or "sandwich inference" can be used to obtain valid standard errors.  David Freedman wrote an #link("https://www.stat.berkeley.edu/~census/mlesan.pdf")[opinionated review] of robust inference.

- _Estimating equations regression_ -- this involves reweighting the OLS estimator to obtain efficient estimates with valid standard errors in the presence of dependence.  A basic example would be generalized least squares (GLS).  A more broadly applicable approach is "generalized estimating equations" (GEE).

- _Fixed effects regression_ -- this involves "one hot coding" the block (cluster) variable to produce a potentially large set of dummy variables that are included in the regression along with the other covariates. There is an extensive literature on the relationship between fixed effects and random effects approaches to modeling clustered data.  This literature includes the #link("https://casrai.org/guides/hausman-test-fixed-vs-random-effects")[Hausman specification test] which in principle can be used to assess whether fixed or random effects are more appropriate, but has limited utility in practice. An advantage of the fixed effects approach is that it does not assume a model for the cluster effects. The main drawback of the fixed effects approach is that when we have a large number of small blocks, there is limited information to estimate the fixed effects parameters, and the estimates of parameters for variables of interest (shared parameters) may be inconsistent. This is known as the _Neyman-Scott problem_.

= Model formulas and long form data

Most modern software for fitting multilevel models expects the data to be in _long form_, meaning that there is one row of data per observation.  Repeated observations within a block result in multiple rows of data.  This is in contrast to _wide form_ data where there is one row of data per block, with different columns within a row corresponding to repeated observations within a block.  Long form is usually preferred because it is more flexible, easily accommodating unbalanced data where the number or alignment of repeated measures varies across the blocks.

For example in the case of the two-way layout $y_(i j)$ with $i$ indexing blocks and $j$ indexing observations within blocks, we restructure the data so that $tilde(y)_k$, $i_k$, and $j_k$ contain the values of $y_(i j)$, $i$, and $j$ for a single data point, where $k=1, ..., N$ indexes the collection of all observations.

#link("https://www.academia.edu/48792788/Graham_Neil_Wilkinson_1927_2016")[Graham Wilkinson] and CE Rogers introduced a formula language for regression models accommodating complex forms of nested and crossed random effects that is now standard across most software packages for regression analysis.  In this formalism, the "random intercepts" model discussed above can be expressed using the formula `y ~ x1 + x2 + (1 | b)`, where the special syntax `(1 | b)` indicates that the model has a random intercept, with distinct values of $b$ defining groups that each have their own random intercept. The formula for a model with random slopes can be expressed with the formula `y ~ x1 + x2 + (1 + x1 | b)`.

== Predicting random effects

There are three distinct types of values in a multilevel regression: the data, the random effects, and the parameters.

- The data are always observed, and above would be denoted $y$, $x$, along with batch or group labels. The data can be further partitioned into data that are modeled as random ($y$), and data that are conditioned upon so can be viewed as either fixed (deterministic) or random ($x$).

- Parameters are unknown deterministic (nonrandom) quantities to be estimated from the data. In a multilevel analysis, the parameters can be partitioned into the _mean structure parameters_ $beta$ and the _variance structure parameters_. For the random intercepts model, the variance structure parameters are $sigma^2$ and $tau^2$ (or $tau_alpha^2$, $tau_beta^2$), and more generally would be denoted $Psi$ and $sigma^2$ or $Sigma$.

- The random effects $alpha_i$ and $beta_i$, and the "errors" $epsilon_(i j)$ are latent random variables that are not observed.

In frequentist statistics, we _estimate_ parameters and _predict_ unobserved random variables. When we predict the random effects we usually use an approach called #link("https://arnabc74.github.io/linmod/blup.pdf")[Best Linear Unbiased Prediction] (BLUP). BLUPs utilize a form of _partial pooling_ that is adaptive to the amount of information in the data that is informative about the value of a random effect.  In the setting of the random intercepts model $y_(i j) = alpha  + alpha_i + epsilon_(i j)$, the BLUP for group $i$ is a weighted average of the group mean $overline(y)_(i dot.c)$ and the overall mean $overline(y)_(dot.c dot.c)$.  Specifically, it is

$
hat(alpha)_i = lambda_i dot.c overline(y)_(i dot.c) + (1 - lambda_i) dot.c overline(y)_(dot.c dot.c),
$

where

$
lambda_i = tau^2 / (tau^2 + frac(sigma^2, n_i, style: "horizontal")) =
theta / (theta + frac(1, n_i, style: "horizontal")),
$

where $theta = frac(tau^2, sigma^2, style: "horizontal") = frac("ICC", (1-"ICC"), style: "horizontal")$. This allows us to easily see how the BLUP is adaptive to the sample size and the intraclass correlation coefficient.  With larger sample size and/or greater ICC, more weight is placed on the group mean, whereas with smaller sample size and/or lesser ICC, more weight is placed on the overall mean.

The BLUP depends on parameters such as $tau^2$ and $sigma^2$ that must be estimated.  In practice, the estimates are plugged into the BLUP formula to obtain the so-called eBLUP (estimated BLUP).  While the BLUP is linear in the data, the eBLUP is not, and arguably the eBLUP is not "best" or "unbiased" either.  Nevertheless, it is the most common and practical way to predict random effects.

The difference between estimation and prediction can be subtle. One way of understanding this issue is that parameters determine the distribution of every data value, and thus as we gain more and more data, the parameter estimates will become arbitrarily precise (this is _statistical consistency_). Random effects generally relate to only a small number of observations, which does not necessarily increase as our sample size increases. For example, we may have a longitudinal study in which we have $n$ people observed at birth and at age five years. Suppose we use the model with formula `y ~ x + (1 | b)` to describe this data. We can let $n$ grow to recover the parameters of the model, which are $beta_0$ (the intercept), $beta_1$ (the slope for $x$), $tau^2$ (the variance of the random intercepts), and $sigma^2$ (the unexplained variation). As $n$ grows, we will recover these four parameters to arbitrary precision. However if we use the BLUP $hat(b)_i$ to predict the random intercept $b_i$, we will only ever have two observations for case $i$ and therefore the prediction cannot be consistent for the truth.

= Generalized linear multilevel regression

We may wish to use a GLM-like method to accommodate a non-linear single index mean structure via a link function, and a specified mean-variance relationship, while also accommodating non-independence in the data. Generalized linear multilevel models (also known as GLIMMIX models) have been developed for this purpose.

For a setting with a single set of blocks (i.e. a random intercept model), the mean structure of a GLIMMIX model is

$
g(E[y_(i j) | x_(i j), eta_i]) = beta' x_(i j) + eta_i
$

where $eta_i$ is a random effect with mean zero and variance $tau^2$.  The marginal mean structure is usually not possible to express, since it involves integrating $g^(-1)(beta' x_(i j) + eta_i)$ over the random effects distibution.

As with conventional GLMs, there is a mean/variance relationship, so the conditional variance is

$
"Var"[y_(i j) | x_(i j), eta_i] = phi dot.c V(E[y_(i j) | x_(i j), eta_i])
$

for a variance function $V: RR -> RR^+$ and a scale parameter $phi$.

GLIMMIX models do not enjoy the distributional robustness of conventional GLMs. For example, if we model the data as Poisson (given random effects), the data need to actually follow a Poisson distribution in order for most theoretical guarantees to hold. In contrast, in a conventional GLM, obtaining valid results from a "Poisson model" only requires that the conditional mean holds for mean structure consistency, and that the conditional variance holds for correct uncertainty assessment.

A major phenomenon that arises in the multilevel GLM setting with a non-linear link function is that the marginal and conditional covariate effects differ. That is, in a GLIMMIX model $beta_1$ is the change in expected response (on the scale of the link function) for a unit change in $x_1$, for a fixed value of the random effect $eta$. For example, using a log link we have the "subject-specific" effect

$
E[y_(i j) | x_(i j) = x_a, eta_i] / E[y_(i j) | x_(i j) = x_b, eta_i] = exp(beta'(x_a - x_b)),
$

whereas the "population average" effect

$
E[y_(i j) | x_(i j) = x_a] / E[y_(i j) | x_(i j) = x_b]
$

cannot usually be expressed in closed form.

Another important aspect of GLIMMIX models is that in practice they are quite difficult to fit using maximum likelihood methods. While algorithms and software exist for this purpose, fitting such models can be slow and issues such as non-convergence can occur.
