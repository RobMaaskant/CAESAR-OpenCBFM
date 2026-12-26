#ifndef _Matrix_H_
#define _Matrix_H_

#include "Complex.h"
#include <iostream>
#include <assert.h>

using namespace std;

template <typename T> class Matrix;

/*template <typename T>
class RefMatrix;*/

template <typename T> Matrix<T> Trans(Matrix<T> &);

template <typename T> Matrix<T> Sum(Matrix<T> &, const unsigned int);

template <typename T> Matrix<T> Unique(Matrix<T> &, double);

template <typename T> Matrix<T> Reshape(Matrix<T> &, unsigned int, unsigned int);

template <typename T> ostream &operator<<(ostream &, const Matrix<T> &);

template <typename T> class Matrix {
    T *A;
    T *A_Nonaligned;
    unsigned int NoOfRows, NoOfCols;
    int Partition(T *, Matrix<unsigned int> &, int, int);
    void QuickSort(T *, Matrix<unsigned int> &, int, int);

  public:
    Matrix();
    Matrix(const unsigned int);
    Matrix(const unsigned int, const unsigned int);
    Matrix(const Matrix &);
    ~Matrix();
    unsigned int Size(const unsigned int) const;
    T &operator()(const unsigned int, const unsigned int);
    T &operator()(const unsigned int);
    const T &operator()(const unsigned int) const;
    Matrix operator()(const Matrix<unsigned int> &) const;
    //  RefMatrix<T> operator() (const Matrix<unsigned int>&);
    Matrix operator+(const Matrix &) const;
    Matrix operator+(const T) const;
    void operator++();
    Matrix operator-(const Matrix &) const;
    Matrix operator-(const T) const;
    void operator--();
    Matrix operator*(const Matrix &) const;
    Matrix operator*(const T) const;
    Matrix operator/(const T) const;
    Matrix<unsigned int> operator==(const T) const;
    Matrix &operator=(const Matrix &);
    void Clear();
    double MatrixNorm() const;
    Matrix GetColumn(const unsigned int) const;
    void SetColumn(const unsigned int, const Matrix &);
    Matrix GetRow(const unsigned int) const;
    void SetRow(const unsigned int, const Matrix &);
    //void ConcatRows (const Matrix&, const Matrix&);
    T GetMax(unsigned int &) const;
    Matrix<double> absMat() const;
    Matrix<unsigned int> Sort();
    int find(T, double) const;
    friend Matrix Trans<>(Matrix &);
    friend Matrix Sum<>(Matrix<T> &, const unsigned int);
    friend Matrix Unique<>(Matrix &, double);
    friend Matrix<double> UniqueRows(Matrix<double> &, double);
    friend void RestoreSequence(Matrix<double> &, Matrix<unsigned int> &, double);
    friend Matrix<unsigned int> SortRows(Matrix<double> &, double);
    friend Matrix<unsigned int> IsMember(Matrix<double> &, Matrix<double> &, double);
    friend Matrix<unsigned int> IsRowMember(Matrix<double> &, Matrix<double> &, double);
    friend Matrix<unsigned int> IsRowMember(Matrix<double> &, Matrix<double> &,
                                            Matrix<unsigned int> &, double);
    friend Matrix<unsigned int>
    IsRowMember(Matrix<double> &, Matrix<double> &, const Matrix<unsigned int> &,
                Matrix<unsigned int> &,
                double); // For already sorted rows in matrix 2, sorted index needed
    friend Matrix<Complex> Herm(Matrix<Complex> &);
    friend Matrix Reshape<>(Matrix &, unsigned int, unsigned int);
    friend void MappingOfRWGsOnMesh(Matrix<unsigned int> &, Matrix<unsigned int> &,
                                    Matrix<double> &, const Matrix<unsigned int> &,
                                    Matrix<double> &, const Matrix<unsigned int> &);
    friend ostream &operator<< <>(ostream &, const Matrix<T> &);
    friend class Matrix<double>;
    friend class Matrix<unsigned int>;
};

/*
template <typename T>
class RefMatrix {
    T** Aptr;
    unsigned int NoOfRows, NoOfCols;
public:
    RefMatrix (Matrix<T>& M, const Matrix<unsigned int>& Index) {
        Aptr=new T*[Index.Size(0)*Index.Size(1)];
        for(unsigned int n=0; n<Index.Size(0)*Index.Size(1); n++) {
            Aptr[n]=&M(Index(n));
        }
    }
    ~RefMatrix () {delete[] Aptr;};
    const RefMatrix& operator= (const Matrix<T>& B) {
        for(unsigned int n=0; n<B.Size(0)*B.Size(1); n++) {
            *Aptr[n] = B(n);
        }
        return *this;
    }
};*/

template <typename T> inline T &Matrix<T>::operator()(const unsigned int m, const unsigned int n) {
    assert((m < NoOfRows) && (n < NoOfCols));
    return A[m * NoOfCols + n];
}

template <typename T> inline const T &Matrix<T>::operator()(const unsigned int n) const {
    return A[n];
}

template <typename T> Matrix<T> Trans(Matrix<T> &Mat) {
    Matrix<T> MatTemp(Mat.NoOfCols, Mat.NoOfRows);
    for (unsigned int m = 0; m < Mat.NoOfRows; m++)
        for (unsigned int n = 0; n < Mat.NoOfCols; n++)
            MatTemp(n, m) = Mat(m, n);
    return MatTemp;
}

template <typename T> Matrix<T> Sum(Matrix<T> &Mat1, const unsigned int Dim) {
    assert(Dim == 0 | Dim == 1);
    if (Dim == 0) {
        Matrix<T> Mat2(1, Mat1.NoOfCols);
        for (unsigned int n = 0; n < Mat1.NoOfCols; n++)
            for (unsigned int m = 0; m < Mat1.NoOfRows; m++)
                Mat2.A[n] += Mat1.A[m * Mat1.NoOfCols + n];
        return Mat2;
    } else {
        Matrix<T> Mat2(Mat1.NoOfRows, 1);
        for (unsigned int m = 0; m < Mat1.NoOfRows; m++)
            for (unsigned int n = 0; n < Mat1.NoOfCols; n++)
                Mat2.A[m] += Mat1.A[m * Mat1.NoOfCols + n];
        return Mat2;
    }
}

template <typename T>
Matrix<T> Reshape(Matrix<T> &Mat, unsigned int NoOfRows, unsigned int NoOfCols) {
    assert(NoOfRows * NoOfCols == Mat.NoOfRows * Mat.NoOfCols);
    Matrix<T> MatTemp(NoOfRows, NoOfCols);
    unsigned int Index(0);
    for (unsigned int n = 0; n < NoOfCols; n++)
        for (unsigned int m = 0; m < NoOfRows; m++) {
            MatTemp(m, n) = Mat(Index);
            Index++;
        }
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
