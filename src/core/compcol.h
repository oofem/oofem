/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */


// Inspired by SPARSELib++
/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
/*             ********   ***                                 SparseLib++    */
/*          *******  **  ***       ***      ***               v. 1.5c        */
/*           *****      ***     ******** ********                            */
/*            *****    ***     ******** ********              R. Pozo        */
/*       **  *******  ***   **   ***      ***                 K. Remington   */
/*        ********   ********                                 A. Lumsdaine   */
/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
/*                                                                           */
/*                                                                           */
/*                     SparseLib++ : Sparse Matrix Library                   */
/*                                                                           */
/*               National Institute of Standards and Technology              */
/*                        University of Notre Dame                           */
/*              Authors: R. Pozo, K. Remington, A. Lumsdaine                 */
/*                                                                           */
/*                                 NOTICE                                    */
/*                                                                           */
/* Permission to use, copy, modify, and distribute this software and         */
/* its documentation for any purpose and without fee is hereby granted       */
/* provided that the above notice appear in all copies and supporting        */
/* documentation.                                                            */
/*                                                                           */
/* Neither the Institutions (National Institute of Standards and Technology, */
/* University of Notre Dame) nor the Authors make any representations about  */
/* the suitability of this software for any purpose.  This software is       */
/* provided ``as is'' without expressed or implied warranty.                 */
/*                                                                           */
/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/

/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/
/*        Compressed column sparse matrix  (O-based, Fortran)            */
/*+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++*/


#ifndef compcol_h
#define compcol_h

#include "sparsemtrx.h"
#include "intarray.h"

#define _IFT_CompCol_Name "csc"

namespace oofem {
/**
 * Implementation of sparse matrix stored in compressed column storage.
 */
class OOFEM_EXPORT CompCol : public SparseMtrx
{
protected:

    FloatArray val; // data values (nz_ elements)
    IntArray rowind;    // row_ind (nz_ elements)
    IntArray colptr;    // col_ptr (dim_[1]+1 elements)

    int base;              // index base: offset of first element
    int nz;                // number of nonzeros

public:
    /** Constructor. Before any operation an internal profile must be built.
     * @see buildInternalStructure
     */
    CompCol(int n=0);
    /// Copy constructor
    CompCol(const CompCol & S);
    /// Assignment operator
    CompCol &operator = ( const CompCol & C );
    /// Destructor
    virtual ~CompCol() { }

    // Overloaded methods:
    std::unique_ptr<SparseMtrx> clone() const override;
    void times(const FloatArray &x, FloatArray &answer) const override;
    void timesT(const FloatArray &x, FloatArray &answer) const override;
    void times(double x) override;
    int buildInternalStructure(EngngModel *, int, const UnknownNumberingScheme &s) override;
    int assemble(const IntArray &loc, const FloatMatrix &mat) override;
    int assemble(const IntArray &rloc, const IntArray &cloc, const FloatMatrix &mat) override;
    /// assemble only adds into entries of the profile built beforehand (structure from the same location arrays)
    bool supportsConcurrentAssembly() const override { return true; }
    bool canBeFactorized() const override { return false; }
    void zero() override;
    double &at(int i, int j) override;
    double at(int i, int j) const override;
    void toFloatMatrix(FloatMatrix &answer) const override;
    void printYourself() const override;
    const char* giveClassName() const override { return "CompCol"; }
    SparseMtrxType giveType() const override { return SMT_CompCol; }
    bool isAsymmetric() const override { return true; }

    // Breaks encapsulation, but access is needed for PARDISO and SuperLU solvers;
    FloatArray &giveValues() { return val; }
    IntArray &giveRowIndex() { return rowind; }
    IntArray &giveColPtr() { return colptr; }

    // Methods needed by SuperLU interface
    const int giveNumberOfNonzeros() {return nz;}

    const double &values(int i) const { return val[i]; }
    const int &row_ind(int i) const { return rowind[i]; }
    const int &col_ptr(int i) const { return colptr[i]; }

protected:
    /**
     * Work arrays of the parallel matrix-vector product (timesInParallel): a vector per thread, kept zero between
     * the products, and the range of its rows written in the last one.
     */
    struct ParallelProductWork {
        std::vector< FloatArray >y;
        std::vector< int >lo, hi;
    };
    mutable ParallelProductWork parallelWork;
    /**
     * Matrix-vector product answer = A.x in parallel (OpenMP), if the matrix is large enough (see
     * SparseMtrx::giveParallelMinSize) and more threads are available outside of a parallel region; false
     * otherwise (then nothing is computed). The columns are split statically among the threads, each summing
     * into its own vector; the vectors are then added row by row, in the order of the threads, over the rows
     * each thread wrote. For a given number of threads the result is reproducible.
     * @param lowerSymmetric The receiver holds the lower triangle of a symmetric matrix (SymCompCol), diagonal first.
     */
    bool timesInParallel(const FloatArray &x, FloatArray &answer, bool lowerSymmetric) const;

    /***********************************/
    /*  General access function (slow) */
    /***********************************/
    /// implements 0-based access
    double operator() (int i, int j) const;
    /// implements 0-based access
    double &operator() (int i, int j);
};
} // end namespace oofem
#endif // compcol_h
