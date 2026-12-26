// OpenMoM EFIE interface for one RWG pair. All coordinates are in metres.
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    double vertex[3][3];
    double freeVertex[3];
    double centre[3];
    double radius;
} Support;

typedef struct {
    double re;
    double im;
} Reaction;

Reaction openMomEFIE(const Support test[2], const Support source[2], double lm, double ln, double k,
                     double eta, int ground, int reciprocal);

#ifdef __cplusplus
}
#endif
