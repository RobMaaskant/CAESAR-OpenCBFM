#ifndef _MatlabIO_H_
#define _MatlabIO_H_

#include <mat.h>
#include <vector>
#include "NodeList.h"
#include "TriList.h"
#include "RWGList.h"
#include "Matrix.h"
#include "Complex.h"

extern double Freq;
extern double Mur;
extern double Mu;
extern double Epsr;
extern double Eps;
extern double Omega;
extern double k;
extern bool InfGND;

class SimData {
    friend class BlockBatch;
    MATFile *pMatIn, *pMatIn2, *pMatOut;
    RWGList RWGs;
    NodeList Nodes;
    TriList Triangles;
    vector<unsigned int> SourceRWGs;
    vector<unsigned int> ObservationRWGs;

  public:
    unsigned rwgCount = 0;
    Matrix<double> ImageOffsetPositions;
    double ThetaScan, PhiScan;
    double TolACA;
    bool UseACA;
    unsigned int NoOfUpperTriMoMBlocks;
    unsigned int TotNoOfMoMBlocks;
    unsigned int NoOfUnitCellRWGs;
    bool CBFMethod;
    bool MLCBFM;
    bool CompressBlocks;
    bool UseSymmetryReducedMoMMatrix;
    bool SelfBlock;
    bool OverlappingBlocks;
    bool RadiationEfficiency;
    Matrix<Complex> Jobservation, Jsource;
    const vector<unsigned int> &GetSourceRWGs();
    const vector<unsigned int> &GetObservationRWGs();
    const RWGList &GetRWGList();
    Matrix<Complex> ZBlock;
    SimData(const char *);
    void LoadRWGsBlockData(const char *);
    void SaveMatrix(const char *, const char *, Matrix<unsigned int> &);
    void SaveMatrix(const char *, const char *, Matrix<double> &);
    void SaveMatrix(const char *, const char *, Matrix<Complex> &);
    ~SimData() {};
};

#endif //_MatlabIO_H_
