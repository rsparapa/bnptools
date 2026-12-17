
## BART: Bayesian Additive Regression Trees
## Copyright (C) 2026 Robert McCulloch and Rodney Sparapani
## matrix.equals.R

## This program is free software; you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation; either version 2 of the License, or
## (at your option) any later version.

## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.

## You should have received a copy of the GNU General Public License
## along with this program; if not, a copy is available at
## https://www.R-project.org/Licenses/GPL-2

matrix.equals=function(D, E) {
    matrix.array <- c('matrix', 'array')
    equals <- all(class(D) == matrix.array)
    if(equals) equals <- all(class(E) == matrix.array)
    if(!equals) stop("Both arguments must be matrices")
    D.dim <- dim(D)
    if(equals) equals <- all(D.dim == dim(E))
    if(equals && (prod(D.dim)>0)) {
        D.na <- is.na(D)
        E.na <- is.na(E)
        if(all(D.na) || all(E.na))
            stop("Matrices must not be completely missing")
        equals <- all(D.na == E.na)
        if(equals) equals <- all(D[!D.na] == E[!D.na])
    }
    return(equals)
}

## validation checks

## matrix.equals(NA, matrix(0, 0, 0)) ## error
## matrix.equals(matrix(0, 0, 0), matrix(0, 0, 0))   ## true
## matrix.equals(matrix(0, 0, 0), matrix(0L, 0, 0))  ## true
## matrix.equals(matrix(0, 0, 0), matrix(0, 1, 0))   ## false (edge case)
## matrix.equals(matrix(NA, 0, 0), matrix(NA, 0, 0)) ## true
## matrix.equals(matrix(NA, 0, 0), matrix(NA, 1, 0)) ## false (edge case)
## matrix.equals(matrix(NA, 2, 3), matrix(NA, 2, 3)) ## error
## matrix.equals(matrix(NA, 2, 3), matrix(NA, 3, 2)) ## false
## matrix.equals(matrix(c(1:5, NA), 2, 3), matrix(c(1:5, NA), 2, 3)) ## true
## matrix.equals(matrix(c(1:5, NA), 2, 3), matrix(c(1:5, NA), 3, 2)) ## false
## matrix.equals(matrix(c(1:5, NA), 2, 3), matrix(1:6, 3, 2))        ## false
## matrix.equals(matrix(0.5+c(1:5, NA)-0.5, 2, 3), matrix(c(1:5, NA), 2, 3)) ## true
