#ifndef Complex_H
#define Complex_H

//#include <emmintrin.h>
#include <iostream>
#include <math.h>
#include <complex>

#define CSSE2inline __inline __attribute__((__always_inline__))

#define CSSE2builtin(f)                                                                            \
    __complex__ double z;                                                                          \
    _mm_storeu_pd((double *)&z, c.z);                                                              \
    z = __builtin_c##f(z);                                                                         \
    return _mm_loadu_pd((double *)&z);

class ComplexSSE2;

//-ffast-math -msse2 -mfpmath=sse,387
//#define CSSE2

#ifdef CSSE2
typedef ComplexSSE2 Complex;

class ComplexSSE2 {
    __m128d z;

  public:
    CSSE2inline ComplexSSE2() {}
    CSSE2inline ComplexSSE2(const __m128d c) : z(c) {}
    CSSE2inline ComplexSSE2(const double &re) : z(_mm_set_sd(re)) {}
    CSSE2inline ComplexSSE2(const double &re, const double &im) : z(_mm_set_pd(im, re)) {}

    CSSE2inline double real() const {
        double d;
        _mm_storel_pd(&d, z);
        return d;
    }
    friend CSSE2inline double real(const ComplexSSE2 c) {
        return c.real();
    }
    CSSE2inline double imag() const {
        double d;
        _mm_storeh_pd(&d, z);
        return d;
    }
    friend CSSE2inline double imag(const ComplexSSE2 c) {
        return c.imag();
    }

    CSSE2inline const ComplexSSE2 &operator=(const double &d) {
        z = _mm_set_sd(d);
        return *this;
    }
    CSSE2inline const ComplexSSE2 &operator=(const ComplexSSE2 c) {
        z = c.z;
        return *this;
    }

    CSSE2inline bool operator==(const double &d) {
        return imag() == 0.0 && real() == d;
    }
    CSSE2inline bool operator==(const ComplexSSE2 c) const {
        return imag() == c.imag() && real() == c.real();
    }
    CSSE2inline bool operator!=(const double &d) {
        return imag() != 0.0 || real() != d;
    }
    CSSE2inline bool operator!=(const ComplexSSE2 c) const {
        return imag() != c.imag() || real() != c.real();
    }

    CSSE2inline ComplexSSE2 operator+(const double &d) const {
        return _mm_add_pd(_mm_load_sd(&d), z);
    }
    CSSE2inline ComplexSSE2 operator+(const ComplexSSE2 c) const {
        return _mm_add_pd(z, c.z);
    }
    friend CSSE2inline ComplexSSE2 operator+(const double &d, const ComplexSSE2 c) {
        return c + d;
    }
    CSSE2inline const ComplexSSE2 &operator+=(const double &d) {
        z = _mm_add_pd(z, _mm_load_sd(&d));
        return *this;
    }
    CSSE2inline const ComplexSSE2 &operator+=(const ComplexSSE2 c) {
        z = _mm_add_pd(z, c.z);
        return *this;
    }

    CSSE2inline ComplexSSE2 operator-() const {
        return _mm_sub_pd(_mm_setzero_pd(), z);
    }
    CSSE2inline ComplexSSE2 operator-(const double &d) const {
        return _mm_sub_pd(z, _mm_load_sd(&d));
    }
    CSSE2inline ComplexSSE2 operator-(const ComplexSSE2 c) const {
        return _mm_sub_pd(z, c.z);
    }
    friend CSSE2inline ComplexSSE2 operator-(const double &d, const ComplexSSE2 c) {
        return _mm_sub_pd(_mm_load_sd(&d), c.z);
    }
    CSSE2inline const ComplexSSE2 &operator-=(const double &d) {
        z = _mm_sub_pd(z, _mm_load_sd(&d));
        return *this;
    }
    CSSE2inline const ComplexSSE2 &operator-=(const ComplexSSE2 c) {
        z = _mm_sub_pd(z, c.z);
        return *this;
    }

    CSSE2inline ComplexSSE2 operator*(const double &c) const {
        return _mm_mul_pd(_mm_load1_pd(&c), z);
    }
    CSSE2inline ComplexSSE2 operator*(const ComplexSSE2 c) const {
        __m128d ar, ai, b;
        b = c.z;                               //b = [c.re, c.im]
        ar = _mm_unpacklo_pd(z, z);            //ar = [z.re, z.re];
        ar = _mm_mul_pd(ar, b);                //ar = [c.re*z.re, c.im*z.re];
        ai = _mm_unpackhi_pd(z, z);            //ai = [z.im, z.im];
        ai = _mm_xor_pd(ai, _mm_set_sd(-0.0)); //ai = [-z.im, z.im];
        b = _mm_shuffle_pd(b, b, 1);           //b = [c.im, c.re];
        ai = _mm_mul_pd(ai, b);                //ai = [-c.im*z.im, c.re*Z.im]
        return _mm_add_pd(ar, ai);             //ar = [c.re*z.re-c.im*z.im, c.im*z.re+c.re*Z.im]
    }
    friend CSSE2inline ComplexSSE2 operator*(const double &d, const ComplexSSE2 c) {
        return c * d;
    }
    CSSE2inline const ComplexSSE2 &operator*=(const double &d) {
        z = _mm_mul_pd(z, _mm_load1_pd(&d));
        return *this;
    }
    CSSE2inline const ComplexSSE2 &operator*=(const ComplexSSE2 c) {
        __m128d ar, ai, b;
        b = c.z;                               //b = [c.re, c.im]
        ar = _mm_unpacklo_pd(z, z);            //ar = [z.re, z.re];
        ar = _mm_mul_pd(ar, b);                //ar = [c.re*z.re, c.im*z.re];
        ai = _mm_unpackhi_pd(z, z);            //ai = [z.im, z.im];
        ai = _mm_xor_pd(ai, _mm_set_sd(-0.0)); //ai = [-z.im, z.im];
        b = _mm_shuffle_pd(b, b, 1);           //b = [c.im, c.re];
        ai = _mm_mul_pd(ai, b);                //ai = [-c.im*z.im, c.re*Z.im]
        z = _mm_add_pd(ar, ai);                //z = [c.re*z.re-c.im*z.im, c.im*z.re+c.re*Z.im]
        return *this;
    }

    CSSE2inline ComplexSSE2 operator/(const double &d) const {
        return (ComplexSSE2)_mm_div_pd(z, _mm_load1_pd(&d));
    }
    CSSE2inline ComplexSSE2 operator/(const ComplexSSE2 c) const {
        __m128d ar, ai, b;
        b = c.z;
        ar = _mm_unpacklo_pd(z, z);                 //ar = [z.re, z.re];
        ar = _mm_mul_pd(ar, b);                     //ar = [c.re*z.re, c.im*z.re];
        ar = _mm_xor_pd(ar, _mm_set_pd(-0.0, 0.0)); //ar = [c.re*z.re, -c.im*z.re];
        ai = _mm_unpackhi_pd(z, z);                 //ai = [z.im, z.im];
        b = _mm_shuffle_pd(b, b, 1);                //b = [c.im, c.re];
        ai = _mm_mul_pd(ai, b);                     //ai = [c.im*z.im, c.re*Z.im]
        ar = _mm_add_pd(ar, ai);      //ar = [c.re*z.re+c.im*z.im, -c.im*z.re+c.re*Z.im]
        b = _mm_mul_pd(b, b);         //b  = [c.re*c.re, c.im*c.im]
        ai = _mm_shuffle_pd(b, b, 1); //ai = [c.im*c.im, c.re*c.re];
        ai = _mm_add_pd(ai, b);       //ai = [c.im*c.im+c.re,c.re, c.im*c.im+c.re,c.re];
        return _mm_div_pd(ar, ai);    //ar = d*conj(c)/|c*c|;
    }
    friend CSSE2inline ComplexSSE2 operator/(const double &d, const ComplexSSE2 c) {
        __m128d ar, ai, b;
        b = _mm_xor_pd(c.z, _mm_set_pd(-0.0, 0.0)); //b = [c.re, -c.im];
        ar = _mm_load1_pd(&d);                      //ar = [d, d];
        ar = _mm_mul_pd(ar, b);                     //ar = [d*c.re, -d*c.im];
        b = _mm_mul_pd(b, b);                       //b  = [c.re*c.re, c.im*c.im]
        ai = _mm_shuffle_pd(b, b, 1);               //ai = [c.im*c.im, c.re*c.re];
        ai = _mm_add_pd(ai, b);    //ai = [c.im*c.im+c.re,c.re, c.im*c.im+c.re,c.re];
        return _mm_div_pd(ar, ai); //ar = d*conj(c)/|c*c|;
    }
    CSSE2inline const ComplexSSE2 &operator/=(const double &d) {
        z = _mm_div_pd(z, _mm_load1_pd(&d));
        return *this;
    }
    CSSE2inline const ComplexSSE2 &operator/=(const ComplexSSE2 c) {
        __m128d ar, ai, b;
        b = c.z;
        ar = _mm_unpacklo_pd(z, z);                 //ar = [z.re, z.re];
        ar = _mm_mul_pd(ar, b);                     //ar = [c.re*z.re, c.im*z.re];
        ar = _mm_xor_pd(ar, _mm_set_pd(-0.0, 0.0)); //ar = [c.re*z.re, -c.im*z.re];
        ai = _mm_unpackhi_pd(z, z);                 //ai = [z.im, z.im];
        b = _mm_shuffle_pd(b, b, 1);                //b = [c.im, c.re];
        ai = _mm_mul_pd(ai, b);                     //ai = [c.im*z.im, c.re*Z.im]
        ar = _mm_add_pd(ar, ai);      //ar = [c.re*z.re+c.im*z.im, -c.im*z.re+c.re*Z.im]
        b = _mm_mul_pd(b, b);         //b  = [c.re*c.re, c.im*c.im]
        ai = _mm_shuffle_pd(b, b, 1); //ai = [c.im*c.im, c.re*c.re];
        ai = _mm_add_pd(ai, b);       //ai = [c.im*c.im+c.re,c.re, c.im*c.im+c.re,c.re];
        z = _mm_div_pd(ar, ai);       //ar = d*conj(c)/|c*c|;
        return *this;
    }

    friend CSSE2inline double abs(const ComplexSSE2 c) {
        double d;
        __m128d a = _mm_mul_pd(c.z, c.z);
        __m128d b = _mm_unpackhi_pd(a, a);
        b = _mm_sqrt_pd(_mm_add_pd(b, a));
        _mm_storel_pd(&d, b);
        return d;
    }
    friend CSSE2inline double arg(const ComplexSSE2 c) {
        return atan2(c.imag(), c.real());
    }
    friend CSSE2inline double norm(const ComplexSSE2 c) {
        double d;
        __m128d a = _mm_mul_pd(c.z, c.z);
        __m128d b = _mm_unpackhi_pd(a, a);
        b = _mm_add_pd(b, a);
        _mm_storel_pd(&d, b);
        return d;
    }
    static CSSE2inline ComplexSSE2 polar(const double &rho, const double &theta) {
        return ComplexSSE2(rho * cos(theta), rho * sin(theta));
    }
    friend CSSE2inline ComplexSSE2 conj(const ComplexSSE2 c) {
        return _mm_xor_pd(c.z, _mm_set_pd(-0.0, 0.0));
    }
    friend CSSE2inline ComplexSSE2 cos(const ComplexSSE2 c) {
        CSSE2builtin(cos);
    }
    friend CSSE2inline ComplexSSE2 cosh(const ComplexSSE2 c) {
        CSSE2builtin(cosh);
    }
    friend CSSE2inline ComplexSSE2 exp(const ComplexSSE2 c) {
        CSSE2builtin(exp);
    }
    friend CSSE2inline ComplexSSE2 log(const ComplexSSE2 c) {
        CSSE2builtin(log);
    }
    friend CSSE2inline ComplexSSE2 log10(const ComplexSSE2 c) {
        CSSE2builtin(log10);
    }
    friend CSSE2inline ComplexSSE2 sin(const ComplexSSE2 c) {
        CSSE2builtin(sin);
    }
    friend CSSE2inline ComplexSSE2 sinh(const ComplexSSE2 c) {
        CSSE2builtin(sinh);
    }
    friend CSSE2inline ComplexSSE2 tan(const ComplexSSE2 c) {
        CSSE2builtin(tan);
    }
    friend CSSE2inline ComplexSSE2 tanh(const ComplexSSE2 c) {
        CSSE2builtin(tanh);
    }

    friend std::ostream &operator<<(std::ostream &out, const ComplexSSE2 c) {
        return out << '(' << c.real() << ',' << c.imag() << ')';
    }
};

//#define j ComplexSSE2(0,1);

#else
typedef std::complex<double> Complex;
#endif

#endif // Complex_H
