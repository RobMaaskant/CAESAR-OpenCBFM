#ifndef _Matrix_H_
#define _Matrix_H_

#include "Complex.h"
#include <iostream>

using namespace std;

template <typename T> class Matrix;

template <typename T> Matrix<T> Trans(Matrix<T> &);

template <typename T> ostream &operator<<(ostream &, const Matrix<T> &);

template <typename T> class Matrix {
    T *A;
    T *A_Nonaligned;
    unsigned int NoOfRows, NoOfCols;
    int Partition(double *, Matrix<unsigned int> &, int, int);
    void QuickSort(double *, Matrix<unsigned int> &, int, int);

  public:
    Matrix();
    Matrix(const unsigned int);
    Matrix(const unsigned int, const unsigned int);
    Matrix(const Matrix &);
    ~Matrix();
    unsigned int Size(const unsigned int) const;
    T &operator()(const unsigned int, const unsigned int);
    T &operator()(const unsigned int);
    Matrix operator+(const Matrix &) const;
    Matrix operator-(const Matrix &) const;
    Matrix operator*(const Matrix &) const;
    Matrix operator*(const T) const;
    Matrix operator/(const T) const;
    Matrix operator+=(const Matrix &);
    Matrix operator*=(const Matrix &);
    Matrix operator*=(const T) const;
    Matrix &operator=(const Matrix &);
    double MatrixNorm() const;
    Matrix GetColumn(const unsigned int) const;
    void SetColumn(const unsigned int, const Matrix &);
    Matrix GetRow(const unsigned int) const;
    void SetRow(const unsigned int, const Matrix &);
    T GetMax(unsigned int &) const;
    Matrix<double> absMat() const;
    Matrix<unsigned int> Sort();
    int find(T, double) const;
    friend Matrix Trans<>(Matrix &);
    friend Matrix<Complex> Herm(Matrix<Complex> &);
    friend ostream &operator<< <>(ostream &, const Matrix<T> &);
};

template <typename T> Matrix<T> Trans(Matrix<T> &Mat) {
    Matrix<T> MatTemp(Mat.NoOfCols, Mat.NoOfRows);
    for (unsigned int m = 0; m < Mat.NoOfRows; m++)
        for (unsigned int n = 0; n < Mat.NoOfCols; n++)
            MatTemp(n, m) = Mat(m, n);
    return MatTemp;
}

template <typename T> ostream &operator<<(ostream &out, const Matrix<T> &Mat) {
    for (unsigned int m = 0; m < Mat.NoOfRows; m++) {
        out << endl;
        for (unsigned int n = 0; n < Mat.NoOfCols; n++)
            out << Mat.A[m * Mat.NoOfCols + n] << " ";
    }
    out << endl;
    return out;
}

#endif //_Matrix_H_
