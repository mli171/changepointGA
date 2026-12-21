#' Structured and consensus-guided island model based genetic algorithm
#'
#' Perform the structured and consensus-guided island model genetic algorithm
#' (SC-IMGA) for multiple changepoint detection. The method extends the standard
#' island model genetic algorithm with a changepoint-count-stratified archive,
#' structured birth-death-relocate mutation, two levels of cross-island consensus
#' guidance, and optional objective refinement.
#'
#' For any pre-specified time series model with a specified set of changepoint locations,
#' model fit is evaluated using a fitness function \eqn{Q(\boldsymbol{\theta})},
#' where \eqn{\boldsymbol{\theta}=(\boldsymbol{s},\boldsymbol{\tau},\boldsymbol{\beta})'}
#' denotes the full parameter vector. Here, \eqn{\boldsymbol{s}} denotes the set
#' of model hyperparameters, potentially including the AR or MA orders, the degree
#' of ARIMA differencing, or the periodic AR order for PAR models. The vector
#' \eqn{\boldsymbol{\tau}=\{\tau_{1}, \ldots, \tau_{m}\}} specifies the
#' changepoint locations, with the number of changepoints \eqn{m} inferred as
#' part of the estimation. Each individual chromosome representation is specified as a vector,
#' \deqn{C = (m, \boldsymbol{s}, \boldsymbol{\tau}, N+1)',}
#' where \eqn{m} represents the number of changepoints and is also equivalent to
#' the length of vector \eqn{\boldsymbol{\tau}} containing all the changepoint
#' locations. \eqn{\boldsymbol{s}} contains the integer-valued parameter for time
#' series model structure specification, such as AR, MA, or PAR orders.
#' If no model order selection is desired, then \eqn{\boldsymbol{s}} is omitted
#' and the GA detects changepoints only. The changepoint locations in
#' \eqn{\boldsymbol{\tau}} are integer indices subject to boundary and
#' minimum-spacing constraints. Their number can vary across chromosomes.
#' The value \eqn{N+1} is appended at the end of \eqn{C} to serve as a delimiter
#' marking the boundary of the chromosome.
#'
#' @details
#' Each island has a population and a separate archive. For each observed
#' changepoint count, the archive keeps the best chromosome evaluated by that
#' island, even if the chromosome did not enter its population. With probability
#' \code{archive_prob}, a search step samples a parent from the island's own
#' archive and skips crossover. If an archived count other than the current
#' population best's count is available, only those alternative counts are
#' eligible. Eligible counts are sampled using a mixture of uniform and
#' objective-rank weights.
#'
#' For a given island and target changepoint count, consensus uses only the
#' archive entries at that count from the other islands. The score at a time
#' point is the proportion of those islands with at least one changepoint
#' within \code{consensus_radius}. An island contributes at most one vote per
#' position. Votes are updated whenever a corresponding archive entry is
#' added or improved, rather than only at migration.
#'
#' By default, SC-IMGA uses the structured birth-death-relocate mutation operator
#' \code{mutation_birth_death_relocate}. A birth move adds one changepoint, a death
#' move removes one changepoint, and a relocate move changes the location of one
#' existing changepoint while preserving the number of changepoints.
#'
#' Consensus guidance operates at two levels. When \code{native_consensus = TRUE},
#' the default mutation operator queries consensus at the count that would
#' result from the move: one more for birth, one fewer for death, and the same
#' count for relocation. Added locations favor stronger support and removed
#' locations favor weaker support. The second level samples one of
#' \code{consensus_candidates} proposals using their agreement with the
#' consensus for their respective changepoint counts. Only the selected
#' proposal is scored using the objective. When no consensus is available,
#' within-move choices are unguided and the proposal-level score is neutral.
#'
#' The strength of consensus guidance is controlled by
#' \code{consensus_lambda}. A value of zero removes consensus weighting, whereas
#' larger values increase the influence of cross-island agreement while preserving
#' positive probability for feasible mutation proposals.
#'
#' SC-IMGA also provides objective refinement. The refinement procedure fixes the
#' number of changepoints and sequentially searches feasible integer locations
#' within \code{local_radius} of each current changepoint. A changepoint location
#' is updated only if the corresponding objective value strictly improves.
#'
#' With \code{local_refine = "periodic"}, the best chromosome on each island is
#' refined immediately after migration at intervals of \code{local_every} cycles.
#' An accepted refinement also updates the archive if it improves the entry for
#' that count. With \code{local_refine = "final"}, only the overall best chromosome
#' is refined after the search terminates. Setting \code{local_refine = "none"}
#' disables objective refinement.
#'
#' Setting \code{consensus = FALSE} disables both levels of cross-island consensus
#' but leaves archive sampling enabled.
#' Setting \code{native_consensus = FALSE} disables within-move consensus guidance.
#' Setting \code{consensus_candidates = 1} disables multiple-proposal
#' consensus-guided candidate selection.
#'
#' @param ObjFunc The fitness function to be minimized. Users can specify any R or Rcpp
#' function as the fitness function, setting the input as the potential solution to
#' the optimization problem and returning a numerical value as the output/fitness.
#' Depending on the user-specified chromosome representation, the optimization task
#' can be changepoint detection only or changepoint detection plus model order selection,
#' which can be specified via the \code{option} parameter. When
#' \code{option="both"}, the list \code{prange} must be specified to give the range
#' of model orders.
#' @param N The sample size of the time series.
#' @param prange The default value is \code{NULL} for changepoint detection only task.
#' If both model order selection and changepoint detection are required, the \code{prange}
#' argument should be provided as a list. Each element in this list must specify the range
#' for a corresponding model order parameter, and the length of the list object of
#' \code{prange} must match the number of order parameters to be estimated.
#' @param popSize Total initial population size. Each island receives
#' \code{floor(popSize / numIslands)} chromosomes; any remainder is unassigned.
#' @param numIslands An integer representing the number of islands (sub-populations).
#' @param pcrossover The probability that the crossover operator will apply to
#' the two selected parents' chromosomes to produce the offspring. The typical
#' value is close to 1, with the default setting in this package being 0.95.
#' @param pmutation The probability that the mutation operator applies on one
#' individual chromosome. Similar to the natural mutation process, new genetic
#' information is introduced to the offspring chromosome with a relatively small
#' probability (close to 0), with a default value of 0.3.
#' @param pchangepoint The probability that a changepoint has occurred. User
#' could change this probability based on domain knowledge and the time series
#' length. This probability is used during population initialization and in the
#' creation of new chromosomes by the mutation operator.
#' @param minDist The minimum length between two adjacent changepoints. Default value equals to one.
#' @param mmax The maximum number of changepoints. If \code{NULL}, the default
#' is \code{floor(N / 2 - 1)}.
#' @param lmax The maximum chromosome length, including the count, model-order
#' parameters, changepoint locations, and final delimiter. If \code{NULL}, the
#' default is \code{mmax + length(prange) + 2}.
#' @param maxMig An integer indicates the maximum number of migrations. After
#' conducting \code{maxMig} migrations, the island model GA stops.
#' @param maxgen The number of objective evaluations of offspring per island
#' per migration cycle. Initial population and refinement evaluations are
#' not included in this budget.
#' @param maxconv An integer value is also used for algorithm termination. If
#' the overall best-fitted value remains unchanged after \code{maxconv}
#' consecutive migrations, the island model GA will terminate.
#' @param option A character string controls the optimization task. \code{"cp"}
#' indicates the task is changepoint detection only. \code{"both"} indicates the
#' task will include both changepoint detection and model order selection.
#' @param monitoring Whether to print the best objective value after each
#' migration cycle.
#' @param parallel If \code{TRUE}, evaluate the initial population in parallel
#' using \pkg{foreach} and \pkg{doParallel}. The default is \code{FALSE}.
#' On macOS and Linux this uses the multicore backend; Windows uses a PSOCK
#' cluster. Archive updates, island evolution, migration, and refinement
#' remain sequential. For parallel use, the objective must be deterministic
#' and suitable for use in worker processes; pass required data as arguments
#' or capture them in a closure.
#' @param nCore The number of initialization workers, capped at
#' \code{numIslands}. With \code{NULL}, use up to the number of detected cores
#' and islands. One worker uses the sequential path.
#' @param tol An numerical value with the default value of \code{1e-05}. The
#' tolerance level that helps evaluate whether the two iterations have the same
#' fitness value, which aids in determining GA termination.
#' @param seed An integer with the default value of \code{NULL}. An single
#' integer allows function produce reproducible results.
#' @param popInitialize A function or function name used to initialize the
#' population. It must return a matrix with one chromosome per column.
#' The default is \code{\link{random_population}}.
#' @param suggestions A list object. Default value is \code{NULL}. Each element
#' includes better or more reasonable guessed changepoints locations, which will
#' resulting in one chromosome. If the number of provided suggestions equals to
#' \code{popSize}, all the suggestions will be used as population. If the number
#' of provided suggestions is less than \code{popSize}, the function from
#' \code{popInitialize} will generate the remaining individual chromosomes.
#' The number of provided suggestions cannot be greater than \code{popSize}.
#' Having better \code{suggestions} can help GA converges faster.
#' @param selection A function or sourced function name character string. This
#' GA operator can help select \code{mom} and \code{dad} from current generation
#' population, where \code{dad} is set to have better fit (smaller fitness
#' function values). The default for selection uses the linear rank selection
#' method. See \code{\link{selection_linear_rank}} for example. The function
#' returned object is a list contain the chromosomes for \code{mom} and
#' \code{dad}.
#' @param crossover A function or sourced function name character string. This
#' GA operator can apply crossover to the chosen parents to produce child for
#' next generation with specified probability. The default for crossover uses
#' the uniform crossover method. See \code{\link{uniform_crossover}} for details
#' in the default crossover operator. The function returned object is a vector
#' contain the chromosomes for \code{child}.
#' @param mutation A function or sourced function name character string. This
#' GA operator can apply mutation to the produced \code{child} with the
#' specified probability \code{pmutation}. The default mutation operator for
#' SC-IMGA is \code{\link{mutation_birth_death_relocate}}, which applies a
#' birth, death, or relocation move to the child chromosome.
#' @param consensus Whether to enable cross-island consensus guidance. Archive
#' sampling remains available when consensus is disabled.
#' @param native_consensus Whether to use consensus within each mutation move.
#' A custom mutation operator must accept \code{consensus_by_K} to use this
#' level of guidance.
#' @param consensus_radius A nonnegative integer giving the voting radius. For
#' the target changepoint count, a donor island supports a position if its
#' archive entry contains a changepoint within this radius.
#' @param consensus_lambda A numerical value in \eqn{[0,1)} controlling the
#' strength of consensus guidance. A value of zero removes consensus weighting.
#' @param consensus_candidates A positive integer specifying the number of
#' mutation proposals generated from the same pre-mutation chromosome for
#' proposal-level consensus-guided candidate selection. Setting this value to
#' one disables multiple-proposal candidate selection.
#' @param local_refine A character string specifying the objective refinement
#' strategy. \code{"periodic"} applies refinement during the evolutionary
#' search, \code{"final"} applies refinement only after the evolutionary search
#' terminates, and \code{"none"} disables refinement.
#' @param local_every A positive integer specifying the number of migration
#' cycles between refinement steps when \code{local_refine="periodic"}.
#' @param local_radius A nonnegative integer specifying the maximum distance
#' from the current changepoint location considered during local refinement.
#' @param local_max_passes A positive integer specifying the maximum number of
#' sequential refinement passes through all changepoints.
#' @param archive_prob Probability of drawing a mutation parent from the current
#' island's archive instead of using population selection and crossover.
#' The default is 0.10.
#' @param archive_rank_mix Fraction of archive sampling probability assigned to
#' rank-based weights; the remainder is uniform across eligible counts.
#' The default is 0.90.
#' @param archive_rank_decay Exponential decay rate of archive sampling weights
#' with objective rank. The default is 0.50.
#' @param ... Additional arguments passed to the objective and population
#' initializer when accepted by those functions.
#' @return An object of class \code{cptgascisl}. The \code{search_diagnostics}
#' attribute records initialization, offspring, and refinement objective
#' evaluations, as well as the number of refinement calls. See
#' \code{\link{cptgascisl-class}} for details.
#'
#'
#' @references
#' Li, M. (2026). Structured and Consensus-Guided Island Model Genetic
#' Algorithm for Multiple Changepoint Detection. Manuscript submitted
#' for publication.
#'
#' @seealso
#' \code{\link{cptga}}, \code{\link{cptgaisl}},
#' \code{\link{mutation_birth_death_relocate}}
#'
#' @import stats
#' @import Rcpp
#' @import foreach
#' @import doParallel
#' @import parallel
#' @importFrom methods new
#' @importFrom utils str
#' @useDynLib changepointGA
#' @export
#'
#' @examples
#' \donttest{
#' Ts <- 1000
#' XMatT <- matrix(1, nrow = Ts, ncol = 1)
#' Xt <- ts_sim(
#'   Ts = Ts, beta = 0.5, XMat = XMatT, sigma = 1, phi = 0.5, theta = NULL,
#'   Delta = c(2, -2), CpLoc = c(250, 750), seed = 1234
#' )
#'
#' ## Multiple changepoint detection without model order selection
#'
#' # without suggestions
#' SCGAISLres <- cptgascisl(ObjFunc = arima_bic, N = Ts, XMat = XMatT, Xt = Xt)
#' summary(SCGAISLres)
#' plot(SCGAISLres, data = Xt)
#'
#'
#' # with suggestions
#' suggestions <- list(NULL, 250, c(250, 500), c(250, 625), c(250, 500, 750))
#' SCGAISLres <- cptgascisl(
#'   ObjFunc = arima_bic, 
#'   N = Ts, 
#'   suggestions = suggestions, 
#'   XMat = XMatT, 
#'   Xt = Xt
#' )
#' summary(SCGAISLres)
#' plot(SCGAISLres, data = Xt)
#'
#'
#' ## Multiple changepoint detection with model order selection
#'
#' prange <- list(ar = c(0, 3), ma = c(0, 3))
#'
#' # without suggestions
#' SCGAISLres <- cptgascisl(
#'   ObjFunc = arima_bic_order_pq, N = Ts, prange = prange, 
#'   option = "both", XMat = XMatT, Xt = Xt
#' )
#' summary(SCGAISLres)
#' plot(SCGAISLres, data = Xt)
#'
#'
#' # with suggestions
#' suggestions <- list(NULL, 250, c(250, 500), c(250, 625), c(250, 500, 750))
#'
#' SCGAISLres <- cptgascisl(
#'   ObjFunc = arima_bic_order_pq, N = Ts, prange = prange,
#'   suggestions = suggestions, option = "both", XMat = XMatT, Xt = Xt)
#' summary(SCGAISLres)
#' plot(SCGAISLres, data = Xt)
#' }
cptgascisl <- function(
    ObjFunc,
    N,
    prange = NULL,
    popSize = 200,
    numIslands = 5,
    pcrossover = 0.95,
    pmutation = 0.3,
    pchangepoint = 0.01,
    minDist = 1,
    mmax = NULL,
    lmax = NULL,
    maxMig = 1000,
    maxgen = 50,
    maxconv = 100,
    option = "cp",
    monitoring = FALSE,
    parallel = FALSE,
    nCore = NULL,
    tol = 1e-05,
    seed = NULL,
    popInitialize = "random_population",
    suggestions = NULL,
    selection = "selection_linear_rank",
    crossover = "uniform_crossover",
    mutation = "mutation_birth_death_relocate",
    consensus = TRUE,
    native_consensus = TRUE,
    consensus_radius = 5L,
    consensus_lambda = 0.5,
    consensus_candidates = 5L,
    local_refine = c("periodic", "final", "none"),
    local_every = 5L,
    local_radius = 5L,
    local_max_passes = 1L,
    archive_prob = 0.10,
    archive_rank_mix = 0.90,
    archive_rank_decay = 0.50,
    ...
){
  call <- match.call()
  if (missing(ObjFunc) || !is.function(ObjFunc))
    stop("`ObjFunc` must be a function.")
  if (missing(N)) stop("The sample size must be provided.")
  dots <- list(...)
  integer_arg <- function(x, lower) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x == trunc(x) && x >= lower && x < .Machine$integer.max
  }
  prob_arg <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= 1
  }
  if (!is.null(nCore) && !integer_arg(nCore, 1L)) {
    stop("`nCore` must be a positive integer or NULL.")
  }
  if (!is.logical(consensus) || length(consensus) != 1L || is.na(consensus) ||
      !is.logical(native_consensus) || length(native_consensus) != 1L || is.na(native_consensus)) {
    stop("`consensus` and `native_consensus` must each be TRUE or FALSE.")
  }
  if (!integer_arg(N, 2L) || !integer_arg(popSize, 2L) ||
      !integer_arg(numIslands, 2L) || popSize < 2L * numIslands ||
      !integer_arg(maxMig, 1L) || !integer_arg(maxgen, 1L) ||
      !integer_arg(maxconv, 1L) || !integer_arg(minDist, 1L) ||
      !integer_arg(consensus_radius, 0L) || !integer_arg(consensus_candidates, 1L) ||
      !integer_arg(local_every, 1L) || !integer_arg(local_radius, 0L) ||
      !integer_arg(local_max_passes, 1L)) {
    stop("Invalid sample size, population size, or integer search setting.")
  }
  if (!all(vapply(list(pcrossover, pmutation, pchangepoint, archive_prob,
                       archive_rank_mix, consensus_lambda), prob_arg, logical(1))) ||
      !is.numeric(archive_rank_decay) || length(archive_rank_decay) != 1L ||
      !is.finite(archive_rank_decay) || archive_rank_decay < 0 ||
      !is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0) {
    stop("Invalid probability, archive rank decay, or convergence tolerance.")
  }
  if (pcrossover == 0 && pmutation == 0)
    stop("Enable crossover or mutation so ordinary search steps can produce offspring.")
  option <- match.arg(option, c("cp", "both"))
  
  if (is.null(mmax)) {
    mmax <- floor(N / 2 - 1)
  }
  
  if (is.null(lmax)) {
    lmax <- mmax + length(prange) + 2L
  }
  
  plen <- length(prange)
  
  if (minDist >= N || minDist < 1) {
    stop("Minimum number of locations between two changepoints invalid.")
  }
  
  if (!integer_arg(mmax, 0L) || !integer_arg(lmax, mmax + plen + 2L)) {
    stop("Maximum length of chromosome needs to be larger than (maximum number of changepoints+2).")
  }
  
  if (option == "both" && plen == 0) {
    stop("Opt for changepoint and order search, prange must be provided.")
  }
  
  if (option == "cp" && plen != 0) {
    stop("Opt for changepoint search, prange must be NULL.")
  }
  
  local_refine <- match.arg(local_refine)
  
  if (consensus_lambda < 0 || consensus_lambda >= 1) {
    stop("`consensus_lambda` must be in [0, 1).")
  }
  
  consensus_radius <- as.integer(consensus_radius)
  consensus_candidates <- as.integer(consensus_candidates)
  
  local_every <- as.integer(local_every)
  local_radius <- as.integer(local_radius)
  local_max_passes <- as.integer(local_max_passes)
  
  if (!is.null(seed)) {set.seed(seed)}
  
  if (!is.function(popInitialize)) popInitialize <- get(popInitialize, mode = "function")
  
  if (!is.function(selection)) selection <- get(selection, mode = "function")
  
  if (!is.function(crossover)) crossover <- get(crossover, mode = "function")
  
  if (!is.function(mutation)) {
    mutation <- get(mutation, envir = environment(cptgascisl), mode = "function")
  }
  
  if (consensus && native_consensus && consensus_lambda > 0 && !("consensus_by_K" %in% names(formals(mutation)))) {
    stop("Within-move guidance needs a mutation with `consensus_by_K`; ",
         "set native_consensus = FALSE for a custom unguided mutation.")
  }
  
  mutation_original <- mutation
  
  # S4 object
  object <- new(
    "cptgascisl",
    call = call,
    N = N,
    prange = prange,
    popSize = popSize,
    numIslands = numIslands,
    Islandsize = double(),
    pcrossover = pcrossover,
    pmutation = pmutation,
    pchangepoint = pchangepoint,
    minDist = minDist,
    mmax = mmax,
    lmax = lmax,
    maxMig = maxMig,
    maxgen = maxgen,
    maxconv = maxconv,
    option = option,
    monitoring = monitoring,
    parallel = parallel,
    nCore = nCore,
    tol = tol,
    seed = seed,
    suggestions = suggestions,
    Island = array(),
    IslandFit = matrix(),
    overbestchrom = vector(),
    overbestfit = double(),
    bestfit = vector(),
    countMig = integer(),
    count = integer(),
    convg = integer(),
    consensus = consensus,
    native_consensus = native_consensus,
    consensus_radius = consensus_radius,
    consensus_lambda = consensus_lambda,
    consensus_candidates = consensus_candidates,
    local_refine = local_refine,
    local_every = local_every,
    local_radius = local_radius,
    local_max_passes = local_max_passes,
    n_eval_local = 0
  )
  
  ###### step 1: generate initial population for each island
  if (!is.null(suggestions)) {
    if (!is.list(suggestions)) {
      stop("`suggestions` must be a list.")
    }
    
    if (any(vapply(suggestions, function(x) any(is.na(x)), logical(1)))) {
      stop("NA values are not allowed in `suggestions`.")
    }
    
    n_suggs <- length(suggestions)
    suggestions_mat <- matrix(0L, nrow = lmax, ncol = n_suggs)
    
    for (i in seq_along(suggestions)) {
      idx <- suggestions[[i]]
      
      if (!is.null(idx) && (!is.numeric(idx) || any(!is.finite(idx)) ||
                            any(idx != trunc(idx)) || length(idx) > mmax ||
                            any(idx < 1L + minDist | idx > N - minDist) ||
                            any(diff(idx) < minDist))) {
        stop("Suggestion ", i, " is invalid.")
      }
      
      if (option == "cp") {
        if (is.null(idx)) {
          suggestions_mat[1:2, i] <- c(0L, N + 1L)
        } else {
          idx <- idx[idx > 1 & idx <= N]
          suggestions_mat[1:(length(idx) + 2L), i] <- c(length(idx), idx, N + 1L)
        }
      } else {
        hyper_param <- vapply(
          prange,
          function(x) {
            vals <- seq.int(min(x), max(x))
            vals[sample.int(length(vals), 1L)]
          },
          integer(1)
        )
        
        if (is.null(idx)) {
          suggestions_mat[1:(plen + 2L), i] <- c(0L, hyper_param, N + 1L)
        } else {
          idx <- idx[idx > 1 & idx <= N]
          suggestions_mat[1:(length(idx) + plen + 2L), i] <- c(length(idx), hyper_param, idx, N + 1L)
        }
      }
    }
    
    remain_pop_size <- popSize - n_suggs
    
    if (remain_pop_size > 0) {
      init_args <- c(
        dots,
        list(
          popSize = remain_pop_size,
          prange = prange,
          N = N,
          minDist = minDist,
          pchangepoint = pchangepoint,
          mmax = mmax,
          lmax = lmax
        )
      )
      
      init_args <- .filter_args(init_args, popInitialize)
      pop <- do.call(popInitialize, init_args)
      pop <- cbind(pop, suggestions_mat)
    } else if (remain_pop_size == 0) {
      pop <- suggestions_mat
    } else {
      stop("The number of suggested chromosomes must not exceed `popSize`.")
    }
  } else {
    init_args <- c(
      dots,
      list(
        popSize = popSize,
        prange = prange,
        N = N,
        minDist = minDist,
        pchangepoint = pchangepoint,
        mmax = mmax,
        lmax = lmax
      )
    )
    init_args <- .filter_args(init_args, popInitialize)
    pop <- do.call(popInitialize, init_args)
  }
  
  Islandsize <- floor(popSize / numIslands)
  remainder <- popSize %% numIslands
  shuffled_idx <- sample.int(popSize)
  
  Island <- array(0L, dim = c(lmax, Islandsize, numIslands))
  
  for (k in seq_len(numIslands)) {
    idx_start <- (k - 1L) * Islandsize + 1L
    idx_end <- k * Islandsize
    idx <- shuffled_idx[idx_start:idx_end]
    Island[, , k] <- pop[, idx, drop = FALSE]
  }
  
  if (remainder > 0L) {
    warning(remainder," individuals were unassigned. Consider adjusting `numIslands`.")
    popSize <- numIslands * Islandsize
    object@popSize <- popSize
  }
  
  object@numIslands <- numIslands
  object@Islandsize <- Islandsize
  
  obj_shared <- .filter_args(dots, ObjFunc)
  obj_formals <- setdiff(names(formals(ObjFunc)), "...")
  
  first_param <- obj_formals[1]
  has_plen <- "plen" %in% obj_formals
  
  eval_fitness <- function(chromosome) {
    
    chrom <- trim_chromosome(chromosome, plen)
    
    call_list <- c(
      setNames(list(chrom), first_param),
      if (has_plen) list(plen = plen) else list(),
      obj_shared
    )
    
    out <- do.call(ObjFunc, call_list)
    
    if (!is.numeric(out) || length(out) != 1L)
      stop("`ObjFunc` must return one numeric value per chromosome.")
    if (!is.finite(out)) Inf else as.numeric(out)
  }
  
  parallel_initial_fitness <- function(n_workers) {
    # Send only what workers need to evaluate Q, not the evolving search state.
    objective_env <- list2env(
      list(ObjFunc = ObjFunc, obj_shared = obj_shared, first_param = first_param,
           has_plen = has_plen, plen = plen),
      parent = environment(cptgascisl)
    )
    score_chromosome <- eval_fitness
    environment(score_chromosome) <- objective_env
    
    cl <- NULL
    on.exit({
      foreach::registerDoSEQ()
      if (!is.null(cl)) parallel::stopCluster(cl)
    }, add = TRUE)
    
    if (.Platform$OS.type == "windows") {
      cl <- parallel::makePSOCKcluster(n_workers)
      invisible(parallel::clusterCall(cl, .libPaths, .libPaths()))
      doParallel::registerDoParallel(cl)
    } else {
      doParallel::registerDoParallel(cores = n_workers)
    }
    
    batches <- lapply(seq_len(numIslands), function(k) {
      lapply(seq_len(Islandsize), function(j) Island[, j, k])
    })
    
    `%dopar%` <- foreach::`%dopar%`
    batch <- NULL
    fits <- foreach::foreach(
      batch = batches, .combine = "cbind", .inorder = TRUE,
      .options.multicore = list(set.seed = FALSE)
    ) %dopar% {
      vapply(batch, score_chromosome, numeric(1))
    }
    unname(fits)
  }
  
  get_island_best <- function(pop_mat, fit_vec) {
    best_idx <- which.min(fit_vec)
    list(fit = fit_vec[best_idx], chrom = pop_mat[, best_idx])
  }
  
  # Local refinement with Gauss-Seidel coordinate search
  
  local_refine_chromosome <- function(chromosome, current_fit) {
    chromosome <- as.integer(chromosome)
    K <- chromosome[1L]
    
    if (K <= 0L || local_radius <= 0L || local_max_passes <= 0L) {
      return(
        list(
          chromosome = chromosome,
          fit = current_fit,
          n_eval = 0L,
          improved = FALSE
        )
      )
    }
    
    tau_start <- plen + 2L
    tau <- chromosome[tau_start:(tau_start + K - 1L)]
    
    fit_before <- current_fit
    n_eval <- 0L
    
    for (pass in seq_len(local_max_passes)) {
      improved_in_pass <- FALSE
      
      for (j in seq_len(K)) {
        lower <- if (j == 1L) {
          1L + minDist
        } else {
          tau[j - 1L] + minDist
        }
        
        upper <- if (j == K) {
          N - minDist
        } else {
          tau[j + 1L] - minDist
        }
        
        lower <- max(lower, tau[j] - local_radius)
        upper <- min(upper, tau[j] + local_radius)
        
        if (lower > upper) next
        
        candidates_j <- seq.int(lower, upper)
        candidates_j <- candidates_j[candidates_j != tau[j]]
        
        if (length(candidates_j) == 0L) next
        
        best_tau_j <- tau[j]
        best_fit_j <- current_fit
        
        for (candidate in candidates_j) {
          trial_tau <- tau
          trial_tau[j] <- candidate
          
          trial_chromosome <- chromosome
          trial_chromosome[tau_start:(tau_start + K - 1L)] <- trial_tau
          
          trial_fit <- eval_fitness(trial_chromosome)
          n_eval <- n_eval + 1L
          
          if (is.finite(trial_fit) && trial_fit < best_fit_j) {
            best_tau_j <- candidate
            best_fit_j <- trial_fit
          }
        }
        
        if (best_fit_j < current_fit) {
          tau[j] <- best_tau_j
          current_fit <- best_fit_j
          improved_in_pass <- TRUE
        }
      }
      
      if (!improved_in_pass) break
    }
    
    refined_chromosome <- chromosome
    refined_chromosome[tau_start:(tau_start + K - 1L)] <- tau
    refined_chromosome[tau_start + K] <- N + 1L
    
    list(
      chromosome = refined_chromosome,
      fit = current_fit,
      n_eval = n_eval,
      improved = current_fit < fit_before
    )
  }
  
  # Archive per island, by K. Only evaluated chromosomes can enter it.
  Kmax <- as.integer(min(mmax, lmax - plen - 2L))
  archive_fit <- matrix(Inf, Kmax + 1L, numIslands)
  archive_entries <- lapply(seq_len(numIslands), function(i) new.env(hash=TRUE, parent=emptyenv()))
  archive_ks <- vector("list", numIslands)
  vote_env <- new.env(hash=TRUE, parent=emptyenv())
  
  ## One vote within a radius per donor island per K. Incrementally replace the
  ## old contribution when that island finds a better solution of the same K.
  record_candidate <- function(chrom, q, island_id) {
    if (!is.finite(q)) return(invisible(NULL))
    K <- as.integer(chrom[1L])
    row <- K + 1L
    if (q >= archive_fit[row, island_id]) return(invisible(NULL))
    key <- as.character(K)
    en <- archive_entries[[island_id]]
    old <- get0(key, envir=en, inherits=FALSE, ifnotfound=NULL)
    archive_fit[row, island_id] <<- q
    if (is.null(old)) archive_ks[[island_id]] <<- c(archive_ks[[island_id]], K)
    idx <- integer(0)
    if (consensus && consensus_lambda > 0) {
      if (K > 0L) {
        tau <- as.integer(chrom[plen + 1L + seq_len(K)])
        # Find the positions supported by the new archive entry
        idx <- unique(unlist(lapply(tau, function(tt)
          seq.int(max(1L,tt-consensus_radius),min(N,tt+consensus_radius))),
          use.names=FALSE))
      }
      ## Each island casts at most one vote per position for this K
      # Get the pooled vote counts for this K
      votes <- get0(key, envir=vote_env, inherits=FALSE, ifnotfound=NULL)
      if (is.null(votes)) votes <- list(counts=integer(N), n=0L)
      if (is.null(old)) {
        # first archiv entry for this K
        votes$n <- votes$n + 1L
      } else if (length(old$idx)) {
        # remove votes from this island's previous archive entry for this K
        # since each island contributes at most one vote per position.
        votes$counts[old$idx] <- votes$counts[old$idx] - 1L
      }
      # add one vote per position supported by the new entry
      if (length(idx)) votes$counts[idx] <- votes$counts[idx]+1L
      assign(key, votes, envir = vote_env)
    }
    assign(key,list(chrom=as.integer(chrom),idx=idx),envir=en)
    invisible(NULL)
  }
  
  ## compute consensus for count K using other islands' archive entries.
  get_K_score <- function(K, island_id) {
    key <- as.character(K)
    # get pooled cotes, include island island_id
    votes <- get0(key,envir=vote_env,inherits=FALSE,ifnotfound=NULL)
    if (is.null(votes)) return(NULL)
    own <- get0(key,envir=archive_entries[[island_id]],inherits=FALSE,ifnotfound=NULL)
    # exclude island island_id's entry if it has
    n <- votes$n-as.integer(!is.null(own))
    if(n <= 0L) return(NULL)
    counts <- votes$counts
    if (!is.null(own) && length(own$idx)) counts[own$idx] <- counts[own$idx]-1L
    if (!any(counts > 0L)) return(NULL)
    # find the support fractions of each time points from other islands
    counts/n
  }
  
  ## single island loop ##
  evolve_island <- function(pop, fit, island_id) {
    
    mutation <- mutation_original
    count <- 0L
    
    # Two layers, both conditional on the target model dimension.
    mutate_child <- function(child) {
      old <- as.integer(child)
      K_old <- old[1L]
      tau_old <- if (K_old>0L) old[plen + 1L + seq_len(K_old)] else integer(0)
      args <- list(child = child, prange = prange, minDist = minDist,
                   pchangepoint = pchangepoint, lmax = lmax, mmax = mmax, N = N)
      if (!consensus || consensus_lambda == 0) {
        return(do.call(mutation, .filter_args(args, mutation)))
      }
      proposals <- vector("list", consensus_candidates)
      scores <- rep(0.5, consensus_candidates)
      
      # Cache each eligible target K's vote within this proposal batch only.
      # No archive changes while the batch is being generated.
      cache <- new.env(hash=TRUE,parent=emptyenv())
      lookup <- function(K) {
        key <- as.character(K)
        if (!exists(key,envir=cache,inherits=FALSE))
          assign(key,list(score=get_K_score(K,island_id)),envir=cache)
        get(key,envir=cache,inherits=FALSE)$score
      }
      for (ii in seq_len(consensus_candidates)) {
        # Layer 1: weighted location choice inside BDR.
        proposal <- if (native_consensus) {
          do.call(mutation, c(args, list(consensus_lambda = consensus_lambda,
                                         consensus_by_K = lookup)))
        } else do.call(mutation, .filter_args(args, mutation))
        proposals[[ii]] <- proposal
        new <- as.integer(proposal)
        K_new <- new[1L]
        tau_new <- if (K_new>0L) new[plen + 1L + seq_len(K_new)] else integer(0)
        s <- lookup(K_new)
        added <- setdiff(tau_new,tau_old)
        deleted <- setdiff(tau_old,tau_new)
        changes <- length(added)+length(deleted)
        # Layer 2: added points should have support and removed points should
        # lack support at the proposed dimension. No donors = neutral (0.5).
        if (!is.null(s) && changes>0L) {
          scores[ii] <- (sum(s[added])+sum(1-s[deleted]))/changes
        }
      }
      weights <- (1-consensus_lambda)+consensus_lambda*scores
      chosen <- sample.int(consensus_candidates, 1L, prob = weights)
      
      proposals[[chosen]]
    }
    
    repeat {
      archive_step <- length(archive_ks[[island_id]]) > 0L && runif(1) < archive_prob
      if (archive_step) {
        ## select parent from archives
        ks <- archive_ks[[island_id]]
        pop_K <- as.integer(pop[1L,which.min(fit)])
        alternatives <- ks[ks != pop_K]
        if(length(alternatives)) ks <- alternatives
        if (archive_rank_mix == 0 || length(ks) == 1L) {
          parent_K <- ks[sample.int(length(ks),1L)]
        } else {
          q_k <- archive_fit[ks+1L,island_id]
          ranks <- rank(q_k, ties.method="average")
          w <- exp(-archive_rank_decay*(ranks-min(ranks)))
          p_k <- (1-archive_rank_mix)/length(ks) + archive_rank_mix*w/sum(w)
          parent_K <- ks[sample.int(length(ks),1L,prob=p_k)]
        }
        parent <- get(as.character(parent_K), envir=archive_entries[[island_id]],inherits=FALSE)$chrom
        child <- mutate_child(parent)
        crossed <- FALSE
        mutated <- TRUE
      } else {
        ## normal population routine
        parents <- selection(pop, fit)
        dad <- parents$dad
        mom <- parents$mom
        crossed <- runif(1) <= pcrossover
        child <- if (crossed) crossover(mom, dad, prange, minDist, lmax, N) else dad
        mutated <- runif(1) <= pmutation
        if (mutated) child <- mutate_child(child)
      }
      if (crossed || mutated) {
        fitChild <- eval_fitness(child)
        n_eval_ga <<- n_eval_ga + 1L
        accepted <- is.finite(fitChild) && fitChild < max(fit)
        record_candidate(child, fitChild, island_id)
        if (accepted) {
          pp <- which.max(fit)
          pop[, pp] <- child
          fit[pp] <- fitChild
        }
        count <- count + 1L
      }
      if (count >= maxgen) break
    }
    list(pop = pop, fit = fit)
  }
  
  #####################################
  ####### Formal Starting Point #######
  #####################################
  
  n_eval_ga <- 0L
  n_eval_local <- 0L
  n_refine_calls <- 0L
  
  init_workers <- 1L
  if (parallel) {
    if (is.null(nCore)) {
      available <- parallel::detectCores()
      nCore <- if (is.na(available)) 1L else available
    }
    init_workers <- min(nCore, numIslands)
  }
  object@nCore <- if (parallel) init_workers else nCore
  
  if (init_workers > 1L) {
    IslandFit <- parallel_initial_fitness(init_workers)
  } else {
    IslandFit <- matrix(Inf, Islandsize, numIslands)
    for (k in seq_len(numIslands)) {
      for (j in seq_len(Islandsize)) {
        IslandFit[j, k] <- eval_fitness(Island[, j, k])
      }
    }
  }
  
  # Rebuild the archive in the same island/individual order in both modes.
  for (k in seq_len(numIslands)) {
    for (j in seq_len(Islandsize)) {
      record_candidate(Island[, j, k], IslandFit[j, k], k)
    }
  }
  
  best_slot <- which(IslandFit == min(IslandFit), arr.ind = TRUE)[1L, ]
  best_Q <- IslandFit[best_slot[1L], best_slot[2L]]
  best_C <- Island[, best_slot[1L], best_slot[2L]]
  bestfit <- numeric(maxMig)
  converged <- FALSE
  for (cycle in seq_len(maxMig)) {
    
    Bfit <- rep(Inf, numIslands)
    Bchrom <- matrix(0L, lmax, numIslands)
    
    for (k in seq_len(numIslands)) {
      
      ans <- evolve_island(Island[, , k], IslandFit[, k], k)
      Island[, , k] <- ans$pop
      IslandFit[, k] <- ans$fit
      
      elite <- get_island_best(ans$pop, ans$fit)
      Bfit[k] <- elite$fit
      Bchrom[, k] <- elite$chrom
    }
    
    k_best <- which.min(Bfit)
    if (Bfit[k_best] < best_Q) {
      best_Q <- Bfit[k_best]
      best_C <- Bchrom[, k_best]
    }
    
    # Migrate using pre-migration elites. A migrant does not vote in its new island.
    for (k in seq_len(numIslands)) {
      
      donors <- setdiff(seq_len(numIslands), k)
      donor <- donors[sample.int(length(donors), 1L)]
      
      j <- which.max(IslandFit[, k])
      Island[, j, k] <- Bchrom[, donor]
      IslandFit[j, k] <- Bfit[donor]
    }
    
    if (local_refine == "periodic" && cycle %% local_every == 0L) {
      for (k in seq_len(numIslands)) {
        j <- which.min(IslandFit[, k])
        refined <- local_refine_chromosome(Island[, j, k], IslandFit[j, k])
        n_refine_calls <- n_refine_calls + 1L
        n_eval_local <- n_eval_local + refined$n_eval
        if (refined$fit < IslandFit[j, k]) {
          Island[, j, k] <- refined$chromosome
          IslandFit[j, k] <- refined$fit
          record_candidate(refined$chromosome, refined$fit, k)
          if (refined$fit < best_Q) {
            best_Q <- refined$fit
            best_C <- refined$chromosome
          }
        }
      }
    }
    bestfit[cycle] <- best_Q
    if (monitoring) message("Migration ", cycle, ": best Q = ", best_Q)
    if (cycle >= maxconv && all(is.finite(tail(bestfit[seq_len(cycle)], maxconv))) &&
        check_conv(tail(bestfit[seq_len(cycle)], maxconv), maxconv, tol) == 1L) {
      converged <- TRUE
      break
    }
  }
  if (!is.finite(best_Q)) stop("No chromosome returned a finite objective value.")
  if (local_refine == "final") {
    refined <- local_refine_chromosome(best_C, best_Q)
    n_refine_calls <- n_refine_calls + 1L
    n_eval_local <- n_eval_local + refined$n_eval
    if (refined$fit < best_Q) {
      best_Q <- refined$fit
      best_C <- refined$chromosome
      bestfit[cycle] <- best_Q
      k <- which.min(apply(IslandFit, 2L, min))
      j <- which.min(IslandFit[, k])
      Island[, j, k] <- best_C
      IslandFit[j, k] <- best_Q
    }
  }
  object@Island <- Island
  object@IslandFit <- IslandFit
  object@bestfit <- bestfit[seq_len(cycle)]
  object@overbestchrom <- trim_chromosome(best_C, plen)
  object@overbestfit <- best_Q
  object@countMig <- cycle
  object@count <- cycle * maxgen
  object@convg <- if (converged) 0L else 1L
  object@n_eval_local <- n_eval_local
  attr(object, "search_diagnostics") <- list(
    init_evals = length(IslandFit),
    offspring_evals = n_eval_ga,
    local_evals = n_eval_local,
    refine_calls = n_refine_calls
  )
  object
}