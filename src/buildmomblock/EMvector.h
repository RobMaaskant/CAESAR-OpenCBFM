#ifndef _EMvector_H_
#define _EMvector_H_

#include <math.h>
#include "Complex.h"

using namespace std;

template <typename T> class Vector;

typedef Vector<double> PosVector;
typedef Vector<Complex> FieldVector;

template <typename T> ostream &operator<<(ostream &, const Vector<T> &);

template <typename T> class Vector {
  protected:
    T r[3];

  public:
    Vector() {};
    Vector(const T, const T, const T);
    ~Vector() {};
    const T &x() const;
    const T &y() const;
    const T &z() const;
    Vector<T> operator+(const Vector<T> &) const;
    const Vector<T> &operator+=(const Vector<T> &);
    Vector<T> operator-(const Vector<T> &) const;
    const Vector<T> &operator-=(const Vector<T> &);
    Vector<T> operator/=(const double);
    Vector<T> operator/(const double) const;
    Vector<Complex> operator/(const Complex) const;
    Vector<T> operator/(const Vector<T> &) const;
    T operator[](const unsigned int n) const;
    double VectorNorm() const;
    Vector<T> operator*(const Vector<T> &) const;
    Vector<T> operator*(const double) const;
    template <typename TZ> friend const Vector<TZ> operator*(const double, const Vector<TZ> &);
    const Vector<T> &operator*=(const double);
    template <typename TZ> friend Vector<Complex> operator*(const Complex, const Vector<TZ> &);
    friend Vector<Complex> operator+(const Vector<double> &, const Vector<Complex> &);
    T operator,(const Vector<T> &) const;
    friend Complex operator,(const Vector<Complex> &, const Vector<double> &);
    friend ostream &operator<< <>(ostream &, const Vector<T> &);
    friend class Vector<double>;
    friend class Vector<Complex>;
};

template <typename T> inline Vector<T>::Vector(const T x, const T y, const T z) {
    r[0] = x;
    r[1] = y;
    r[2] = z;
}

template <typename T> inline const T &Vector<T>::x() const {
    return r[0];
}

template <typename T> inline const T &Vector<T>::y() const {
    return r[1];
}

template <typename T> inline const T &Vector<T>::z() const {
    return r[2];
}

template <typename T> inline Vector<T> Vector<T>::operator+(const Vector<T> &Vec) const {
    Vector<T> Temp;
    Temp.r[0] = r[0] + Vec.r[0];
    Temp.r[1] = r[1] + Vec.r[1];
    Temp.r[2] = r[2] + Vec.r[2];
    return Temp;
}

template <typename T> inline const Vector<T> &Vector<T>::operator+=(const Vector<T> &Vec) {
    Vector<T> Temp;
    r[0] += Vec.r[0];
    r[1] += Vec.r[1];
    r[2] += Vec.r[2];
    return *this;
}

template <typename T> inline Vector<T> Vector<T>::operator-(const Vector<T> &Vec) const {
    Vector<T> Temp;
    Temp.r[0] = r[0] - Vec.r[0];
    Temp.r[1] = r[1] - Vec.r[1];
    Temp.r[2] = r[2] - Vec.r[2];
    return Temp;
}

template <typename T> inline const Vector<T> &Vector<T>::operator-=(const Vector<T> &Vec) {
    Vector<T> Temp;
    r[0] -= Vec.r[0];
    r[1] -= Vec.r[1];
    r[2] -= Vec.r[2];
    return *this;
}

template <typename T> inline Vector<T> Vector<T>::operator/=(const double A) {
    r[0] /= A;
    r[1] /= A;
    r[2] /= A;
    return *this;
}

template <typename T> inline Vector<T> Vector<T>::operator/(const double A) const {
    Vector<T> Temp;
    Temp.r[0] = r[0] / A;
    Temp.r[1] = r[1] / A;
    Temp.r[2] = r[2] / A;
    return Temp;
}

template <typename T> inline Vector<Complex> Vector<T>::operator/(const Complex A) const {
    Vector<Complex> Temp;
    Temp.r[0] = r[0] / A;
    Temp.r[1] = r[1] / A;
    Temp.r[2] = r[2] / A;
    return Temp;
}

template <typename T> inline Vector<T> Vector<T>::operator/(const Vector<T> &Vec) const {
    Vector<T> Temp;
    Temp.r[0] = r[0] / Vec.r[0];
    Temp.r[1] = r[1] / Vec.r[1];
    Temp.r[2] = r[2] / Vec.r[2];
    return Temp;
}

template <typename T> inline T Vector<T>::operator[](const unsigned int n) const {
    return r[n];
}

template <> inline double Vector<double>::VectorNorm() const {
    return sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
}

template <> inline double Vector<Complex>::VectorNorm() const {
    return sqrt(real(r[0] * conj(r[0]) + r[1] * conj(r[1]) + r[2] * conj(r[2])));
}

template <typename T> inline Vector<T> Vector<T>::operator*(const Vector<T> &Vec) const {
    Vector<T> Temp;
    Temp.r[0] = r[1] * Vec.r[2] - r[2] * Vec.r[1];
    Temp.r[1] = r[2] * Vec.r[0] - r[0] * Vec.r[2];
    Temp.r[2] = r[0] * Vec.r[1] - r[1] * Vec.r[0];
    return Temp;
}

template <typename T> inline Vector<T> Vector<T>::operator*(const double A) const {
    Vector<T> Temp;
    Temp.r[0] = r[0] * A;
    Temp.r[1] = r[1] * A;
    Temp.r[2] = r[2] * A;
    return Temp;
}

template <typename T> inline const Vector<T> operator*(const double A, const Vector<T> &Vec) {
    return Vec * A;
}

template <typename T> inline const Vector<T> &Vector<T>::operator*=(const double A) {
    r[0] *= A;
    r[1] *= A;
    r[2] *= A;
    return *this;
}

template <typename T> inline Vector<Complex> operator*(const Complex A, const Vector<T> &VecB) {
    return Vector<Complex>(A * VecB.r[0], A * VecB.r[1], A * VecB.r[2]);
}

inline Vector<Complex> operator+(const Vector<double> &VecA, const Vector<Complex> &VecB) {
    return Vector<Complex>(VecA.r[0] + VecB.r[0], VecA.r[1] + VecB.r[1], VecA.r[2] + VecB.r[2]);
}

template <typename T> inline T Vector<T>::operator,(const Vector<T> &Vec) const {
    return (r[0] * Vec.r[0] + r[1] * Vec.r[1] + r[2] * Vec.r[2]);
}

inline Complex operator,(const Vector<Complex> &A, const Vector<double> &B) {
    return (A.r[0] * B.r[0] + A.r[1] * B.r[1] + A.r[2] * B.r[2]);
}

template <typename T> ostream &operator<<(ostream &out, const Vector<T> &Vec) {
    out << "(" << Vec.r[0];
    out << "," << Vec.r[1];
    out << "," << Vec.r[2] << ")";
    return out;
}

template class Vector<double>;
template class Vector<Complex>;

#endif // _EMvector_H_
