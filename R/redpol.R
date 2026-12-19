#' Projection of full polytope into the reduced polytope
#'
#' The function \code{lim.redpol()} takes as input a polytope  and returns its projection into the non-empty reduced polytope.
#' Precisely, taking the polytope \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}} as input, the function returns 
#' \itemize{
#' \item the matrix \code{Z}, basis of the right null space of A and \eqn{x_0} a particular solution of \eqn{P}, used for the reduction: a Chebyshev center, see \code{\link{pol.center}()};
#' \item the matrix \eqn{G'=GZ} and the vector \eqn{H'=H-Gx_0} describing the reduced polytope \eqn{\mathcal{P'}= \{ x \in \mathbb{R}^{n-k}: G'x \geq H'\}} with \eqn{k=\mathtt{rank}(A)}.
#'  }
#'  
#'  The reduction is by default the second step of the pre-processing: apply first
#'  \code{\link{lim.exfoliate}()}, which moves to \code{A} every inequality holding as an
#'  equality on the whole polytope and removes the redundant ones, so that the reduced
#'  polytope has an interior point.
#'
#'  The function \code{full2red()} (resp. \code{red2full()}) turns a sample of points inside the full polytope \eqn{\mathcal{P}} (resp. inside the reduced polytope \eqn{\mathcal{P'}})
#'  into the sample of corresponding points inside the reduced polytope \eqn{\mathcal{P'}} (resp. the full polytope \eqn{\mathcal{P}}).
#'
#'
#' @param lim A list with four components \code{A}, \code{B}, \code{G} and \code{H} representing
#' the polytope to be reduced.
#' @param test A boolean if equal \code{TRUE} checks for additional equalities hidden in
#' inequalities, with \code{\link{pol.exfoliate}()}, and adds them to \code{A}. No
#' inequality is removed. The check is unnecessary after \code{\link{lim.exfoliate}()}.
#' Without any equality, declared or hidden, there is nothing to reduce: this is an error.
#'
#' @return A list with five components; namely:
#' \itemize{
#'   \item \code{G}
#'   \item \code{H}
#'   \item \code{x0}
#'   \item \code{Z}
#'   \item \code{status}, the status of each declared constraint; see
#'     \code{\link{lim.exfoliate}()}, which alone examines the inequalities: they are all
#'     \code{"kept"} before it
#' }
#' 
#' @rdname lim.redpol
#' @importFrom MASS Null
#' @export
#'
#' @examples
#' DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
#' BOWF <- df2lim(DF)
#' BOWFred <- lim.redpol(BOWF)
#' str(BOWFred, max.length = 1)
lim.redpol <-function(lim,test=TRUE){
  P <- .pol_check(lim$G, lim$H); G <- P$G; H <- P$H
  E <- .pol_check_eq(lim$A, lim$B, G); A <- E$A; B <- E$B
  tol=sqrt(.Machine$double.eps) #the smallest positive floating-point number x such that 1 + x != 1 on the current machine
  ## 0. Setup problem
  
  status <- .lim_status(lim, G, A)
  
  ## additional checks for equalities, hidden in inequalities... (Karline S.)
  ineq <- rep(TRUE, nrow(G))
  if (test)   {
    exf <- pol.exfoliate(A, B, G, H)
    A <- exf$A
    B <- exf$B
    ineq <- !exf$implicit
  }
  
  if (is.null(A)){
    stop("no equalities found")
  }
  
  ## find a particular solution x0: a Chebyshev center, strictly interior
  x0 <- pol.center(A = A, B = B, G = G[ineq, , drop = FALSE], H = H[ineq],
                   type = "chebyshev")$center
  
  Z <- .pol_kernel(A, ncol(G)); Z[abs(Z)<tol] <- 0  #x=x0+Zq ; AZ=0
  
  k <- ncol(Z)
  
  ## projection of G and H onto reduced space
  g <- G%*%Z
  h <- H-G%*%x0                                            
  h<-as.numeric(h)
  ## rounding errors: the threshold follows the norm s of a small row, whose coefficients
  ## count; a row constant on {Ax = B} is compared with H as in pol.exfoliate()
  s <- sqrt(rowSums(G^2))
  g[abs(g) < tol * pmin(1, s)] <- 0
  const <- rowSums(g != 0) == 0
  h[abs(h) < tol * ifelse(const, pmax(1, abs(H), s * sqrt(sum(x0^2))), pmin(1, s))] <- 0
  
  return(list("G"=g,"H"=h,"x0"=x0,"Z"=Z,"status"=status))
  
}


#' @rdname lim.redpol
#' @param sample  A matrix where each row corresponds to a point inside either the full or the reduced polytope.
#' @param x0 A numeric vector of size \eqn{n} corresponding to the particular solution used during the reduction.
#' @param Z The matrix used during the reduction of the polytope (returned by \code{lim.redpol()}).
#' @export

red2full<- function(sample,x0,Z){
  res<-x0+Z%*%t(sample)
  x<-t(res)
  
  return(x)
}

#' @rdname lim.redpol
#' @export

full2red<- function(sample,x0,Z){
  res<-solve(t(Z)%*%Z)%*%t(Z)%*%(t(sample)-x0)
  return(t(res))

}
