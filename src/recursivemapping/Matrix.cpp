#include "Matrix.h"
#include <iostream>
#include <assert.h>

using namespace std;

template <typename T> Matrix<T>::Matrix() : A(NULL), A_Nonaligned(NULL), NoOfRows(0), NoOfCols(0) {}

template <> Matrix<double>::Matrix(const unsigned int N) : NoOfRows(1), NoOfCols(N) {
    A_Nonaligned = new double[N + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (double *)(ptr + (sizeof(double) - ((size_t)ptr & (sizeof(double) - 1))));
    assert(A && !((size_t)A & (sizeof(double) - 1)));
    for (unsigned int n = 0; n < N; n++)
        A[n] = 0.0;
}

template <> Matrix<unsigned int>::Matrix(const unsigned int N) : NoOfRows(1), NoOfCols(N) {
    A_Nonaligned = new unsigned int[N + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (unsigned int *)(ptr + (sizeof(unsigned int) - ((size_t)ptr & (sizeof(unsigned int) - 1))));
    assert(A && !((size_t)A & (sizeof(unsigned int) - 1)));
    for (unsigned int n = 0; n < N; n++)
        A[n] = 0;
}

template <> Matrix<Complex>::Matrix(const unsigned int N) : NoOfRows(1), NoOfCols(N) {
    A_Nonaligned = new Complex[N + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (Complex *)(ptr + (sizeof(Complex) - ((size_t)ptr & (sizeof(Complex) - 1))));
    assert(A && !((size_t)A & (sizeof(Complex) - 1)));
    for (unsigned int n = 0; n < N; n++)
        A[n] = Complex(0, 0);
}

template <>
Matrix<double>::Matrix(const unsigned int M, const unsigned int N) : NoOfRows(M), NoOfCols(N) {
    A_Nonaligned = new double[N * M + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (double *)(ptr + (sizeof(double) - ((size_t)ptr & (sizeof(double) - 1))));
    assert(A && !((size_t)A & (sizeof(double) - 1)));
    for (unsigned int n = 0; n < M * N; n++)
        A[n] = 0.0;
}

template <>
Matrix<unsigned int>::Matrix(const unsigned int M, const unsigned int N)
    : NoOfRows(M), NoOfCols(N) {
    A_Nonaligned = new unsigned int[N * M + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (unsigned int *)(ptr + (sizeof(unsigned int) - ((size_t)ptr & (sizeof(unsigned int) - 1))));
    assert(A && !((size_t)A & (sizeof(unsigned int) - 1)));
    for (unsigned int n = 0; n < M * N; n++)
        A[n] = 0;
}

template <>
Matrix<Complex>::Matrix(const unsigned int M, const unsigned int N) : NoOfRows(M), NoOfCols(N) {
    A_Nonaligned = new Complex[N * M + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (Complex *)(ptr + (sizeof(Complex) - ((size_t)ptr & (sizeof(Complex) - 1))));
    assert(A && !((size_t)A & (sizeof(Complex) - 1)));
    for (unsigned int n = 0; n < M * N; n++)
        A[n] = Complex(0, 0);
}

template <typename T> Matrix<T>::Matrix(const Matrix<T> &Mat) {
    //cerr << "In copy" << endl;
    NoOfRows = Mat.NoOfRows;
    NoOfCols = Mat.NoOfCols;
    A_Nonaligned = new T[NoOfRows * NoOfCols + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
    assert(A && !((size_t)A & (sizeof(T) - 1)));
    copy(Mat.A, Mat.A + NoOfRows * NoOfCols, A);
    //  memcpy( A, Mat.A, sizeof(T)*NoOfRows*NoOfCols );
}

template <typename T> Matrix<T>::~Matrix() {
    delete[] A_Nonaligned;
}

template <typename T> unsigned int Matrix<T>::Size(const unsigned int n) const {
    assert(n == 0 || n == 1);
    if (n == 0)
        return NoOfRows;
    else
        return NoOfCols;
}

template <typename T> T &Matrix<T>::operator()(const unsigned int n) {
    if (n >= NoOfCols * NoOfRows) {
        T *Temp_Nonaligned = new T[NoOfCols + 1];
        T *Temp;
        assert(Temp_Nonaligned);
        char *ptr = (char *)Temp_Nonaligned;
        Temp = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(Temp && !((size_t)Temp & (sizeof(T) - 1)));
        copy(A, A + NoOfCols, Temp);
        //      memcpy(Temp,A,sizeof(T)*NoOfCols);
        delete[] A_Nonaligned;
        A_Nonaligned = new T[(n + 1) + 1];
        assert(A_Nonaligned);
        ptr = (char *)A_Nonaligned;
        A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(A && !((size_t)A & (sizeof(T) - 1)));
        copy(Temp, Temp + NoOfCols, A);
        //      memcpy(A,Temp,sizeof(T)*NoOfCols);
        NoOfCols = (n + 1);
        NoOfRows = 1;
        delete[] Temp_Nonaligned;
    }
    return A[n];
}

template <typename T> Matrix<T> Matrix<T>::operator()(const Matrix<unsigned int> &Index) const {
    Matrix<T> Mat(Index.Size(0), Index.Size(1));
    for (unsigned int n = 0; n < Index.Size(0) * Index.Size(1); n++)
        Mat.A[n] = A[Index(n)];
    return Mat;
}

template <typename T> Matrix<T> Matrix<T>::operator+(const Matrix<T> &B) const {
    assert((NoOfRows == B.NoOfRows) && (NoOfCols == B.NoOfCols));
    //Error: matrices cannot be summed, wrong size.
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] + B.A[n];
    return C;
}

template <typename T> Matrix<T> Matrix<T>::operator+(const T B) const {
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] + B;
    return C;
}

template <> void Matrix<double>::operator++() {
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        ++A[n];
}

template <> void Matrix<unsigned int>::operator++() {
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        ++A[n];
}

template <typename T> Matrix<T> Matrix<T>::operator-(const Matrix<T> &B) const {
    assert((NoOfRows == B.NoOfRows) && (NoOfCols == B.NoOfCols));
    //Error: matrices cannot be subtracted, wrong size.
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] - B.A[n];
    return C;
}

template <typename T> Matrix<T> Matrix<T>::operator-(const T B) const {
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] - B;
    return C;
}

template <> void Matrix<double>::operator--() {
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        --A[n];
}

template <> void Matrix<unsigned int>::operator--() {
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        --A[n];
}

template <> Matrix<double> Matrix<double>::operator*(const Matrix<double> &B) const {
    Matrix<double> C(NoOfRows, B.NoOfCols);
    assert(NoOfCols == B.NoOfRows);
    //Error: matrices cannot be multiplied, wrong size.
    for (unsigned int m = 0; m < C.NoOfRows; m++)
        for (unsigned int n = 0; n < C.NoOfCols; n++) {
            C.A[m * B.NoOfCols + n] = 0.0;
            for (unsigned int i = 0; i < NoOfCols; i++)
                C.A[m * B.NoOfCols + n] += A[m * NoOfCols + i] * B.A[i * B.NoOfCols + n];
        }
    return C;
}

template <>
Matrix<unsigned int> Matrix<unsigned int>::operator*(const Matrix<unsigned int> &B) const {
    Matrix<unsigned int> C(NoOfRows, B.NoOfCols);
    assert(NoOfCols == B.NoOfRows);
    //Error: matrices cannot be multiplied, wrong size.
    for (unsigned int m = 0; m < C.NoOfRows; m++)
        for (unsigned int n = 0; n < C.NoOfCols; n++) {
            C.A[m * B.NoOfCols + n] = 0;
            for (unsigned int i = 0; i < NoOfCols; i++)
                C.A[m * B.NoOfCols + n] += A[m * NoOfCols + i] * B.A[i * B.NoOfCols + n];
        }
    return C;
}

template <> Matrix<Complex> Matrix<Complex>::operator*(const Matrix<Complex> &B) const {
    Matrix<Complex> C(NoOfRows, B.NoOfCols);
    assert(NoOfCols == B.NoOfRows);
    //Error: matrices cannot be multiplied, wrong size.
    for (unsigned int m = 0; m < C.NoOfRows; m++)
        for (unsigned int n = 0; n < C.NoOfCols; n++) {
            C.A[m * B.NoOfCols + n] = Complex(0, 0);
            for (unsigned int i = 0; i < NoOfCols; i++)
                C.A[m * B.NoOfCols + n] += A[m * NoOfCols + i] * B.A[i * B.NoOfCols + n];
        }
    return C;
}

template <typename T> Matrix<T> Matrix<T>::operator*(const T B) const {
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] * B;
    return C;
}

template <typename T> Matrix<T> Matrix<T>::operator/(const T B) const {
    Matrix<T> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] / B;
    return C;
}

template <> Matrix<unsigned int> Matrix<unsigned int>::operator==(const unsigned int B) const {
    Matrix<unsigned int> C(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        C.A[n] = A[n] == B;
    return C;
}

template <typename T> Matrix<T> &Matrix<T>::operator=(const Matrix<T> &Mat) {
    //cerr << "In =" << endl;
    NoOfRows = Mat.NoOfRows;
    NoOfCols = Mat.NoOfCols;
    delete[] A_Nonaligned;
    A_Nonaligned = new T[NoOfRows * NoOfCols + 1];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
    assert(A && !((size_t)A & (sizeof(T) - 1)));
    //  memcpy( A, Mat.A, sizeof(T)*NoOfCols*NoOfRows );
    copy(Mat.A, Mat.A + NoOfRows * NoOfCols, A);
    return *this;
}

template <typename T> void Matrix<T>::Clear() {
    delete[] A_Nonaligned;
    A_Nonaligned = new T[2];
    assert(A_Nonaligned);
    char *ptr = (char *)A_Nonaligned;
    A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
    assert(A && !((size_t)A & (sizeof(T) - 1)));
    NoOfRows = 1;
    NoOfCols = 1;
    A[0] = 0;
}

template <> double Matrix<Complex>::MatrixNorm() const {
    double Norm(0.0);
    for (unsigned int n = 0; n < NoOfCols * NoOfRows; n++)
        //Norm+=real(A[n]*conj(A[n]));
        Norm += abs(A[n]) * abs(A[n]);
    return sqrt(Norm);
}

template <> double Matrix<double>::MatrixNorm() const {
    double Norm(0.0);
    for (unsigned int n = 0; n < NoOfCols * NoOfRows; n++)
        Norm += A[n] * A[n];
    return sqrt(Norm);
}

template <typename T> Matrix<T> Matrix<T>::GetColumn(const unsigned int n) const {
    Matrix<T> Mat(NoOfRows, 1);
    assert(n < NoOfCols);
    //Error: index exceeds number of columns.
    for (unsigned int i = 0; i < NoOfRows; i++)
        Mat.A[i] = A[i * NoOfCols + n];
    return Mat;
}

template <typename T> void Matrix<T>::SetColumn(const unsigned int n, const Matrix<T> &Mat) {
    assert(Mat.NoOfRows == NoOfRows);
    //Error: size of vector does not correspond with matrix size.
    if (n >= NoOfCols) {
        T *Temp_Nonaligned = new T[NoOfRows * NoOfCols + 1];
        T *Temp;
        assert(Temp_Nonaligned);
        char *ptr = (char *)Temp_Nonaligned;
        Temp = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(Temp && !((size_t)Temp & (sizeof(T) - 1)));
        copy(A, A + NoOfRows * NoOfCols, Temp);
        //          memcpy( Temp, A, sizeof(T)*NoOfCols );
        delete[] A_Nonaligned;
        A_Nonaligned = new T[(n + 1) * NoOfRows + 1];
        assert(A_Nonaligned);
        ptr = (char *)A_Nonaligned;
        A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(A && !((size_t)A & (sizeof(T) - 1)));
        for (unsigned int m = 0; m < NoOfRows; m++) {
            A[m * (n + 1) + n] = Mat.A[m];
            for (unsigned int i = 0; i < NoOfCols; i++)
                A[m * (n + 1) + i] = Temp[m * NoOfCols + i];
        }
        NoOfCols = (n + 1);
        delete[] Temp_Nonaligned;
    } else
        for (unsigned int m = 0; m < NoOfRows; m++)
            A[m * NoOfCols + n] = Mat.A[m];
}

template <typename T> Matrix<T> Matrix<T>::GetRow(const unsigned int n) const {
    assert((n < NoOfRows) || (NoOfCols == 0));
    // Error: index exceeds number of rows.
    Matrix<T> Mat(1, NoOfCols);
    for (unsigned int i = 0; i < NoOfCols; i++)
        Mat.A[i] = A[n * NoOfCols + i];
    return Mat;
}

template <typename T> void Matrix<T>::SetRow(const unsigned int n, const Matrix<T> &Mat) {
    assert(Mat.NoOfCols == NoOfCols);
    //Error: size of vector does not correspond with matrix size.
    if (n >= NoOfRows) {
        T *Temp_Nonaligned = new T[NoOfRows * NoOfCols + 1];
        assert(Temp_Nonaligned);
        T *Temp;
        char *ptr = (char *)Temp_Nonaligned;
        Temp = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(Temp && !((size_t)Temp & (sizeof(T) - 1)));
        copy(A, A + NoOfRows * NoOfCols, Temp);
        //      memcpy( Temp, A, sizeof(T)*NoOfCols*NoOfRows );
        delete[] A_Nonaligned;
        A_Nonaligned = new T[(n + 1) * NoOfCols + 1];
        assert(A_Nonaligned);
        ptr = (char *)A_Nonaligned;
        A = (T *)(ptr + (sizeof(T) - ((size_t)ptr & (sizeof(T) - 1))));
        assert(A && !((size_t)A & (sizeof(T) - 1)));
        for (unsigned int i = 0; i < NoOfCols; i++) {
            A[n * NoOfCols + i] = Mat.A[i];
            for (unsigned int m = 0; m < NoOfRows; m++) {
                A[m * NoOfCols + i] = Temp[m * NoOfCols + i];
            }
        }
        NoOfRows = (n + 1);
        delete[] Temp_Nonaligned;
    } else
        for (unsigned int m = 0; m < NoOfCols; m++)
            A[n * NoOfCols + m] = Mat.A[m];
}

//template <typename T>
//void Matrix<T>::ConcatRows (const Matrix<T>& Mat1, const Matrix<T>& Mat2) {}

template <> double Matrix<double>::GetMax(unsigned int &Index) const {
    double MaxValue = (A[0] > 0 ? A[0] : -A[0]);
    Index = 0;
    for (unsigned int n = 1; n < NoOfRows * NoOfCols; n++)
        if ((A[n] > MaxValue) || (A[n] < -MaxValue)) {
            MaxValue = (A[n] > 0 ? A[n] : -A[n]);
            Index = n;
        }
    return A[Index];
}

template <> Complex Matrix<Complex>::GetMax(unsigned int &Index) const {
    double MaxValue = abs(A[0]);
    Index = 0;
    for (unsigned int n = 1; n < NoOfRows * NoOfCols; n++)
        if (abs(A[n]) > MaxValue) {
            MaxValue = abs(A[n]);
            Index = n;
        }
    return A[Index];
}

template <> unsigned int Matrix<unsigned int>::GetMax(unsigned int &Index) const {
    unsigned int MaxValue = A[0];
    Index = 0;
    for (unsigned int n = 1; n < NoOfRows * NoOfCols; n++)
        if (A[n] > MaxValue) {
            MaxValue = A[n];
            Index = n;
        }
    return A[Index];
}

template <> Matrix<double> Matrix<double>::absMat() const {
    Matrix<double> TempMat(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        TempMat(n) = (A[n] > 0 ? A[n] : -A[n]);
    return TempMat;
}

template <> Matrix<double> Matrix<Complex>::absMat() const {
    Matrix<double> TempMat(NoOfRows, NoOfCols);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        //TempMat(n)=sqrt(real(A[n]*conj(A[n])));
        TempMat(n) = abs(A[n]);
    return TempMat;
}

template <> int Matrix<double>::Partition(double *A, Matrix<unsigned int> &Index, int p, int r) {
    double x = *(A + r);
    double Temp1;
    unsigned int Temp2, Temp3;
    int l = p - 1;
    for (int i = p; i < r; i++) {
        if (x >= *(A + i)) {
            l++;
            Temp1 = *(A + l);
            *(A + l) = *(A + i);
            *(A + i) = Temp1;
            Temp2 = Index.A[l];
            Index.A[l] = Index.A[i];
            Index.A[i] = Temp2;
        }
    }
    Temp3 = l + 1;
    *(A + r) = *(A + Temp3);
    *(A + Temp3) = x;
    Temp2 = Index.A[r];
    Index.A[r] = Index.A[Temp3];
    Index.A[Temp3] = Temp2;
    return Temp3;
}

template <>
int Matrix<unsigned int>::Partition(unsigned int *A, Matrix<unsigned int> &Index, int p, int r) {
    unsigned int x = *(A + r);
    unsigned int Temp1, Temp2, Temp3;
    int l = p - 1;
    for (int i = p; i < r; i++) {
        if (x >= *(A + i)) {
            l++;
            Temp1 = *(A + l);
            *(A + l) = *(A + i);
            *(A + i) = Temp1;
            Temp2 = Index.A[l];
            Index.A[l] = Index.A[i];
            Index.A[i] = Temp2;
        }
    }
    Temp3 = l + 1;
    *(A + r) = *(A + Temp3);
    *(A + Temp3) = x;
    Temp2 = Index.A[r];
    Index.A[r] = Index.A[Temp3];
    Index.A[Temp3] = Temp2;
    return Temp3;
}

template <> void Matrix<double>::QuickSort(double *A, Matrix<unsigned int> &Index, int p, int r) {
    if (p < r) {
        int q = Partition(A, Index, p, r);
        QuickSort(A, Index, p, q - 1);
        QuickSort(A, Index, q + 1, r);
    }
}

template <>
void Matrix<unsigned int>::QuickSort(unsigned int *A, Matrix<unsigned int> &Index, int p, int r) {
    if (p < r) {
        int q = Partition(A, Index, p, r);
        QuickSort(A, Index, p, q - 1);
        QuickSort(A, Index, q + 1, r);
    }
}

template <> Matrix<unsigned int> Matrix<double>::Sort() {
    Matrix<unsigned int> Index(NoOfRows, NoOfCols);
    double *Mat = new double[NoOfRows * NoOfCols];
    copy(A, A + NoOfRows * NoOfCols, Mat);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        Index.A[n] = n;
    QuickSort(Mat, Index, 0, NoOfRows * NoOfCols - 1);
    delete[] Mat;
    return Index;
}

template <> Matrix<unsigned int> Matrix<unsigned int>::Sort() {
    Matrix<unsigned int> Index(NoOfRows, NoOfCols);
    unsigned int *Mat = new unsigned int[NoOfRows * NoOfCols];
    copy(A, A + NoOfRows * NoOfCols, Mat);
    for (unsigned int n = 0; n < NoOfRows * NoOfCols; n++)
        Index(n) = n;
    QuickSort(Mat, Index, 0, NoOfRows * NoOfCols - 1);
    delete[] Mat;
    return Index;
}

template <> int Matrix<double>::find(double Value, double Tol) const {
    unsigned int n = 0;
    unsigned int Nmax = NoOfRows * NoOfCols;
    while (n < Nmax && ((A[n] - Value) > Tol || (A[n] - Value) < -Tol))
        n += 1;
    if (n < Nmax)
        return n;
    else
        return -1;
}

template <> int Matrix<Complex>::find(Complex Value, double Tol) const {
    unsigned int n = 0;
    unsigned int Nmax = NoOfRows * NoOfCols;
    while (n < Nmax && abs(A[n] - Value) > Tol)
        n += 1;
    if (n < Nmax)
        return n;
    else
        return -1;
}

template <> int Matrix<unsigned int>::find(unsigned int Value, double Tol) const {
    unsigned int n = 0;
    unsigned int Nmax = NoOfRows * NoOfCols;
    while (n < Nmax && (A[n] - Value) > Tol)
        n += 1;
    if (n < Nmax)
        return n;
    else
        return -1;
}

Matrix<Complex> Herm(Matrix<Complex> &Mat) {
    Matrix<Complex> MatTemp(Mat.NoOfCols, Mat.NoOfRows);
    for (unsigned int m = 0; m < Mat.NoOfRows; m++)
        for (unsigned int n = 0; n < Mat.NoOfCols; n++)
            MatTemp(n, m) = conj(Mat(m, n));
    return MatTemp;
}

template <> Matrix<double> Unique(Matrix<double> &Mat, double Tol) {
    Matrix<unsigned int> Index = Mat.Sort();
    Matrix<double> MatTemp;
    double New(0.0), Prev(0.0);
    unsigned int Count(0);
    for (unsigned int n = 0; n < Index.Size(0) * Index.Size(1); n++) {
        New = Mat(Index(n));
        if (abs(New - Prev) > Tol | (n == 0)) {
            MatTemp(Count) = New;
            Count++;
            Prev = New;
        }
    }
    return MatTemp;
}

template <> Matrix<unsigned int> Unique(Matrix<unsigned int> &Mat, double Tol) {
    Matrix<unsigned int> Index = Mat.Sort();
    Matrix<unsigned int> MatTemp;
    unsigned int New(0), Prev(0);
    unsigned int Count(0);
    for (unsigned int n = 0; n < Index.Size(0) * Index.Size(1); n++) {
        New = Mat(Index(n));
        if ((New - Prev) > Tol | (n == 0)) {
            MatTemp(Count) = New;
            Count++;
            Prev = New;
        }
    }
    return MatTemp;
}

Matrix<double> UniqueRows(Matrix<double> &Mat, double Tol) {
    Matrix<unsigned int> Index = SortRows(Mat, Tol);
    Matrix<double> MatTemp(1, Mat.Size(1)), New(1, Mat.Size(1)), Prev(1, Mat.Size(1));
    unsigned int Count(0);
    for (unsigned int n = 0; n < Index.Size(0); n++) {
        New = Mat.GetRow(Index(n));
        if (((New - Prev).MatrixNorm() > Tol) | (n == 0)) {
            MatTemp.SetRow(Count, New);
            Count++;
            Prev = New;
        }
    }
    return MatTemp;
}

void RestoreSequence(Matrix<double> &Mat, Matrix<unsigned int> &I, double Tol) {
    unsigned int Count1(0), Count2(0), Start, NoOfElements(Mat.NoOfRows * Mat.NoOfCols);
    assert(Mat.NoOfRows * Mat.NoOfCols);
    double Prev(Mat.A[I.A[0]]), Next;
    Matrix<double> IndexArray1;
    Matrix<unsigned int> IndexArray2;
    while (Count2 < NoOfElements - 1) {
        Start = Count2;
        IndexArray1(Count1) = I.A[Count2];
        Count2++;
        Next = Mat.A[I.A[Count2]];
        while ((abs(Prev - Next) < Tol) && (Count2 < NoOfElements)) {
            Count1++;
            IndexArray1(Count1) = I.A[Count2];
            Count2++;
            if (Count2 < NoOfElements) {
                Next = Mat.A[I.A[Count2]];
            }
        }
        if (IndexArray1.NoOfCols == 1)
            IndexArray2 = Matrix<unsigned int>(1);
        else
            IndexArray2 = IndexArray1.Sort();
        for (unsigned int p = 0; p < IndexArray2.NoOfCols; p++)
            I.A[Start + p] =
                (unsigned int)(IndexArray1.A[IndexArray2.A[p]]); //IndexArray2.Size(1)-p-1
        Count1 = 0;
        IndexArray1.Clear();
        Prev = Next;
    }
}

Matrix<unsigned int> SortRows(Matrix<double> &Mat, double Tol) {
    Matrix<double> Temp(Mat.NoOfRows, 1);
    Matrix<unsigned int> TempVal(1), Index(Mat.NoOfRows, 1), Index1(Mat.NoOfRows, 1),
        Index2(Mat.NoOfRows, 1);
    for (unsigned int n = 0; n < Mat.NoOfRows; n++) {
        TempVal(0) = n;
        Index.SetRow(n, TempVal);
    }
    for (unsigned int n = Mat.NoOfCols; n > 0; n--) {
        for (unsigned int m = 0; m < Mat.NoOfRows; m++)
            Temp.A[m] = Mat.A[Index.A[m] * Mat.NoOfCols + (n - 1)];
        Index1 = Temp.Sort(); // Sort column-wise
        RestoreSequence(Temp, Index1,
                        Tol); // Make sure that equal numbers keep their order in the sorted array
        for (unsigned int m = 0; m < Mat.NoOfRows; m++)
            Index2.A[m] = Index.A[Index1.A[m]];
        Index = Index2;
    }
    return Index;
}

Matrix<unsigned int> IsMember(Matrix<double> &Mat1, Matrix<double> &Mat2, double Tol) {
    Matrix<unsigned int> Mat(Mat1.NoOfRows, Mat1.NoOfCols);
    double RefValue2;
    unsigned int m(0);
    Matrix<unsigned int> Index1 = Mat1.Sort();
    Matrix<unsigned int> Index2 = Mat2.Sort();

    double RefValue1(Mat1.A[Index1.A[m]]);
    unsigned int Length1(Mat1.NoOfRows * Mat1.NoOfCols);
    unsigned int Length2(Mat2.NoOfRows * Mat2.NoOfCols);
    for (unsigned int n = 0; n < Length2; n++) {
        RefValue2 = Mat2.A[Index2.A[n]];
        if (RefValue1 < RefValue2) {
            while ((RefValue1 < RefValue2) && (m < Length1)) {
                m++;
                if (m < Length1)
                    RefValue1 = Mat1.A[Index1.A[m]];
            }
        }
        if (abs(RefValue1 - RefValue2) < Tol) {
            while ((abs(RefValue1 - RefValue2) < Tol) && (m < Length1)) {
                Mat.A[Index1.A[m]] = 1;
                m++;
                if (m < Length1)
                    RefValue1 = Mat1.A[Index1.A[m]];
            }
        }
    }
    return Mat;
}

Matrix<unsigned int> IsRowMember(Matrix<double> &Mat1, Matrix<double> &Mat2, double Tol) {
    Matrix<unsigned int> Mat(Mat1.NoOfRows, 1);
    unsigned int m(0), n(0);
    assert(Mat1.NoOfCols == Mat2.NoOfCols);
    Matrix<unsigned int> Index1 = SortRows(Mat1, Tol);
    Matrix<unsigned int> Index2 = SortRows(Mat2, Tol);

    Matrix<double> RefRow1 = Mat1.GetRow(Index1.A[0]);
    Matrix<double> RefRow2 = Mat2.GetRow(Index2.A[0]);
    unsigned int ColNo;
    while (m < Mat1.NoOfRows && n < Mat2.NoOfRows) {
        ColNo = 0;
        while ((abs(RefRow1.A[ColNo] - RefRow2.A[ColNo]) < Tol) && (ColNo < Mat1.NoOfCols))
            ColNo++;
        if (ColNo == Mat1.NoOfCols) {
            Mat.A[Index1.A[m]] = 1;
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else if (RefRow1.A[ColNo] < RefRow2.A[ColNo]) {
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else {
            n++;
            if (n < Mat2.NoOfRows)
                RefRow2 = Mat2.GetRow(Index2.A[n]);
        }
    }
    return Mat;
}

Matrix<unsigned int> IsRowMember(Matrix<double> &Mat1, Matrix<double> &Mat2,
                                 Matrix<unsigned int> &Index, double Tol) {
    Matrix<unsigned int> Mat(Mat1.NoOfRows, 1);
    Index = Matrix<unsigned int>(Mat1.NoOfRows, 1);
    unsigned int m(0), n(0);
    assert(Mat1.NoOfCols == Mat2.NoOfCols);
    Matrix<unsigned int> Index1 = SortRows(Mat1, Tol);
    Matrix<unsigned int> Index2 = SortRows(Mat2, Tol);

    Matrix<double> RefRow1 = Mat1.GetRow(Index1.A[0]);
    Matrix<double> RefRow2 = Mat2.GetRow(Index2.A[0]);
    unsigned int ColNo;
    while (m < Mat1.NoOfRows && n < Mat2.NoOfRows) {
        ColNo = 0;
        while ((abs(RefRow1.A[ColNo] - RefRow2.A[ColNo]) < Tol) && (ColNo < Mat1.NoOfCols))
            ColNo++;
        if (ColNo == Mat1.NoOfCols) {
            Mat.A[Index1.A[m]] = 1;
            Index.A[Index1.A[m]] = Index2.A[n];
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else if (RefRow1.A[ColNo] < RefRow2.A[ColNo]) {
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else {
            n++;
            if (n < Mat2.NoOfRows)
                RefRow2 = Mat2.GetRow(Index2.A[n]);
        }
    }
    return Mat;
}

Matrix<unsigned int> IsRowMember(Matrix<double> &Mat1, Matrix<double> &Mat2,
                                 const Matrix<unsigned int> &Index2, Matrix<unsigned int> &Index,
                                 double Tol) {
    Matrix<unsigned int> Mat(Mat1.NoOfRows, 1);
    Index = Matrix<unsigned int>(Mat1.NoOfRows, 1);
    unsigned int m(0), n(0);
    assert(Mat1.NoOfCols == Mat2.NoOfCols);
    Matrix<unsigned int> Index1 = SortRows(Mat1, Tol);
    //Matrix<unsigned int> Index2=SortRows(Mat2); Rows of matrix are assumed to be already sorted and given by Index2 !!

    Matrix<double> RefRow1 = Mat1.GetRow(Index1.A[0]);
    Matrix<double> RefRow2 = Mat2.GetRow(Index2.A[0]);
    unsigned int ColNo;
    while (m < Mat1.NoOfRows && n < Mat2.NoOfRows) {
        ColNo = 0;
        while ((abs(RefRow1.A[ColNo] - RefRow2.A[ColNo]) < Tol) && (ColNo < Mat1.NoOfCols))
            ColNo++;
        if (ColNo == Mat1.NoOfCols) {
            Mat.A[Index1.A[m]] = 1;
            Index.A[Index1.A[m]] = Index2.A[n];
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else if (RefRow1.A[ColNo] < RefRow2.A[ColNo]) {
            m++;
            if (m < Mat1.NoOfRows)
                RefRow1 = Mat1.GetRow(Index1.A[m]);
        } else {
            n++;
            if (n < Mat2.NoOfRows)
                RefRow2 = Mat2.GetRow(Index2.A[n]);
        }
    }
    return Mat;
}

template class Matrix<double>;
template class Matrix<unsigned int>;
template class Matrix<Complex>;

/*
template <typename T>
RefMatrix<T> Matrix<T>::operator() (const Matrix<unsigned int>& Index) {
    return RefMatrix<T>(*this,Index);
};*/
