#ifndef _EMfunc_H_
#define _EMfunc_H_

#include "Matrix.h"
#include "EMvector.h"
#include "RWGList.h"
#include "Triangle.h"
#include "Complex.h"
#include <vector>

extern double Freq;
extern double Mur;
extern double Mu;
extern double Epsr;
extern double Eps;
extern double Omega;
extern double k;
extern bool InfGND;

extern const double M_PI;

const double Mu0(4 * M_PI * 1e-7);
const double Eps0(1 / (36 * M_PI * 1e9));

void BuildImpedanceMatrixBlock(const vector<unsigned int> &, const vector<unsigned int> &,
                               const RWGList &, Matrix<Complex> &, bool, bool, Matrix<Complex> &);

void BuildImpedanceMatrixBlockACA(const vector<unsigned int> &, const vector<unsigned int> &,
                                  const RWGList &, const double &, Matrix<Complex> &,
                                  Matrix<Complex> &, bool UseMoMBlockSymmetry, bool,
                                  Matrix<Complex> &);

#endif //_EMfunc_H_
