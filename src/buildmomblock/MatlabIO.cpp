#include "MatlabIO.h"
#include <iostream>
#include <sstream>
#ifdef _WIN32
#include <io.h>
#include <windows.h>
#define F_OK 0
#else
#include <unistd.h>
#endif

#include "../MatChecks.h"
using namespace std;

const vector<unsigned int> &SimData::GetSourceRWGs() {
    return SourceRWGs;
}

const vector<unsigned int> &SimData::GetObservationRWGs() {
    return ObservationRWGs;
}

const RWGList &SimData::GetRWGList() {
    return RWGs;
}

SimData::SimData(const char *iFName) {
    pMatIn = openChecked(iFName, "r");

    mxArray *pData1 = readChecked(pMatIn, "Freq");
    Freq = *mxGetPr(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "Mur");
    Mur = *mxGetPr(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "Epsr");
    Epsr = *mxGetPr(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "CBFMethod");
    CBFMethod = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "MLCBFM");
    MLCBFM = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "CompressBlocks");
    CompressBlocks = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "UseSymmetryReducedMoMMatrix");
    UseSymmetryReducedMoMMatrix = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "NoOfUpperTriMoMBlocks");
    NoOfUpperTriMoMBlocks = *((unsigned int *)mxGetData(pData1));
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "TotNoOfMoMBlocks");
    TotNoOfMoMBlocks = *((unsigned int *)mxGetData(pData1));
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "NoOfUnitCellRWGs");
    NoOfUnitCellRWGs = *((unsigned int *)mxGetData(pData1));
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "InfGND");
    InfGND = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "Nodes");
    double *pValue = mxGetPr(pData1);
    unsigned int NoOfElements = mxGetNumberOfElements(pData1);
    unsigned int n;
    for (n = 0; n < NoOfElements / 3; n++)
        Nodes.AddNode(PosVector(*(pValue + n), *(pValue + n + NoOfElements / 3),
                                *(pValue + n + 2 * NoOfElements / 3)));
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "ImageOffsetPositions");
    pValue = mxGetPr(pData1);
    NoOfElements = mxGetNumberOfElements(pData1);
    Matrix<double> Temp(NoOfElements / 3, 3);
    unsigned int Count(0);
    for (n = 0; n < 3; n++) {
        for (unsigned int m = 0; m < NoOfElements / 3; m++) {
            Temp(m, n) = *(pValue + Count);
            Count++;
        }
    }
    ImageOffsetPositions = Temp;
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "ScanAngle");
    pValue = mxGetPr(pData1);
    if (pValue != NULL) {
        ThetaScan = *pValue;
        PhiScan = *(pValue + 1);
    }
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "Tris");
    unsigned int *pValue1 = (unsigned int *)mxGetData(pData1);
    NoOfElements = mxGetNumberOfElements(pData1);
    mxArray *pData2 = readChecked(pMatIn, "Zs");
    if (mxIsComplex(pData2)) {
        mxComplexDouble *pValue2 = mxGetComplexDoubles(pData2);
        for (n = 0; n < NoOfElements / 3; n++)
            Triangles.AddTri(Triangle(*(pValue1 + n) - 1, *(pValue1 + n + NoOfElements / 3) - 1,
                                      *(pValue1 + n + 2 * NoOfElements / 3) - 1,
                                      Complex((pValue2 + n)->real, (pValue2 + n)->imag), Nodes));
    } else {
        double *pValue2 = mxGetPr(pData2);
        for (n = 0; n < NoOfElements / 3; n++)
            Triangles.AddTri(Triangle(*(pValue1 + n) - 1, *(pValue1 + n + NoOfElements / 3) - 1,
                                      *(pValue1 + n + 2 * NoOfElements / 3) - 1,
                                      Complex(*(pValue2 + n), 0), Nodes));
    }
    mxDestroyArray(pData1);
    mxDestroyArray(pData2);
    pData1 = readChecked(pMatIn, "RadiationEfficiency");
    RadiationEfficiency = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "RWGs");
    pValue1 = (unsigned int *)mxGetData(pData1);
    NoOfElements = mxGetNumberOfElements(pData1);
    rwgCount = NoOfElements / 6;
    for (n = 0; n < NoOfElements / 6; n++)
        RWGs.AddRWG(RWG(*(pValue1 + n) - 1, *(pValue1 + n + NoOfElements / 6) - 1,
                        *(pValue1 + n + 2 * NoOfElements / 6) - 1,
                        *(pValue1 + n + 3 * NoOfElements / 6) - 1,
                        *(pValue1 + n + 4 * NoOfElements / 6) - 1,
                        *(pValue1 + n + 5 * NoOfElements / 6) - 1, Nodes, Triangles));
    mxDestroyArray(pData1);
    matClose(pMatIn);
}

void SimData::LoadRWGsBlockData(const char *iFName) {
    pMatIn = openChecked(iFName, "r");

    unsigned int m;
    unsigned int n;
    mxArray *pData1 = readChecked(pMatIn, "SourceRWGs");
    unsigned int *pValue1 = (unsigned int *)mxGetData(pData1);
    unsigned int NoOfElements = mxGetNumberOfElements(pData1);
    SourceRWGs.clear();
    for (n = 0; n < NoOfElements; n++)
        SourceRWGs.push_back(*(pValue1 + n) - 1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "ObservationRWGs");
    pValue1 = (unsigned int *)mxGetData(pData1);
    NoOfElements = mxGetNumberOfElements(pData1);
    ObservationRWGs.clear();
    for (n = 0; n < NoOfElements; n++)
        ObservationRWGs.push_back(*(pValue1 + n) - 1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "TolACA");
    TolACA = *mxGetPr(pData1);
    mxDestroyArray(pData1);
    pData1 = readChecked(pMatIn, "UseACA");
    UseACA = mxIsLogicalScalarTrue(pData1);
    mxDestroyArray(pData1);
    if (CBFMethod) {
        ostringstream FileName;
        pData1 = readChecked(pMatIn, "SelfBlock");
        SelfBlock = mxIsLogicalScalarTrue(pData1);
        mxDestroyArray(pData1);
        pData1 = readChecked(pMatIn, "OverlappingBlocks");
        OverlappingBlocks = mxIsLogicalScalarTrue(pData1);
        mxDestroyArray(pData1);
        pData1 = readChecked(pMatIn, "EquivObservationBlock");
        unsigned int EquivObservationBlock = *((unsigned int *)mxGetData(pData1));
        mxDestroyArray(pData1);
        pData1 = readChecked(pMatIn, "EquivSourceBlock");
        unsigned int EquivSourceBlock = *((unsigned int *)mxGetData(pData1));
        mxDestroyArray(pData1);
        if (CompressBlocks) {
            FileName.str("");
            FileName << "CBFsBlock" << EquivObservationBlock << ".mat";
            pMatIn2 = openChecked(FileName.str().c_str(), "r");
            mxArray *pData2 = readChecked(pMatIn2, "J_CBFs");
            const mwSize *Dim = mxGetDimensions(pData2);
            mxComplexDouble *pValue2 = mxGetComplexDoubles(pData2);
            Jobservation = Matrix<Complex>(Dim[0], Dim[1]);
            unsigned int Count(0);
            for (n = 0; n < *(Dim + 1); n++) {
                for (m = 0; m < *Dim; m++) {
                    Jobservation(m, n) = Complex((pValue2 + Count)->real, (pValue2 + Count)->imag);
                    Count++;
                }
            }
            mxDestroyArray(pData2);
            matClose(pMatIn2);
            if (EquivSourceBlock) { // If 0 then source RWGs are the connection RWGs, so J_CBFs basically eye(...)
                FileName.str("");
                FileName << "CBFsBlock" << EquivSourceBlock << ".mat";
                pMatIn2 = openChecked(FileName.str().c_str(), "r");
                pData1 = readChecked(pMatIn2, "J_CBFs");
                mxComplexDouble *pValue2 = mxGetComplexDoubles(pData1);
                Dim = mxGetDimensions(pData1);
                Jsource = Matrix<Complex>(Dim[0], Dim[1]);
                Count = 0;
                for (n = 0; n < *(Dim + 1); n++) {
                    for (m = 0; m < *Dim; m++) {
                        Jsource(m, n) = Complex((pValue2 + Count)->real, (pValue2 + Count)->imag);
                        Count++;
                    }
                }
                mxDestroyArray(pData1);
                matClose(pMatIn2);
            } else
                Jsource = Matrix<Complex>(0, 0);
        }
    }
    matClose(pMatIn);
}

void SimData::SaveMatrix(const char *oFileName, const char *VarName, Matrix<unsigned int> &Mat) {
    if (_access(oFileName, F_OK) == 0)
        pMatOut = openChecked(oFileName, "u");
    else
        pMatOut = openChecked(oFileName, "w");
    mxArray *pMat = mxCreateDoubleMatrix(Mat.Size(0), Mat.Size(1), mxREAL);
    double *pReal = mxGetPr(pMat);
    unsigned int Count = 0;
    for (unsigned int n = 0; n < Mat.Size(1); n++) {
        for (unsigned int m = 0; m < Mat.Size(0); m++) {
            *(pReal + Count) = Mat(m, n);
            Count++;
        }
    }
    writeChecked(pMatOut, VarName, pMat);
    matClose(pMatOut);
    mxDestroyArray(pMat);
}

void SimData::SaveMatrix(const char *oFileName, const char *VarName, Matrix<double> &Mat) {
    if (_access(oFileName, F_OK) == 0)
        pMatOut = openChecked(oFileName, "u");
    else
        pMatOut = openChecked(oFileName, "w");
    mxArray *pMat = mxCreateDoubleMatrix(Mat.Size(0), Mat.Size(1), mxREAL);
    double *pReal = mxGetPr(pMat);
    unsigned int Count = 0;
    for (unsigned int n = 0; n < Mat.Size(1); n++) {
        for (unsigned int m = 0; m < Mat.Size(0); m++) {
            *(pReal + Count) = Mat(m, n);
            Count++;
        }
    }
    writeChecked(pMatOut, VarName, pMat);
    matClose(pMatOut);
    mxDestroyArray(pMat);
}

void SimData::SaveMatrix(const char *oFileName, const char *VarName, Matrix<Complex> &Mat) {
    if (_access(oFileName, F_OK) == 0)
        pMatOut = openChecked(oFileName, "u");
    else
        pMatOut = openChecked(oFileName, "w");
    mxArray *pMat = mxCreateDoubleMatrix(Mat.Size(0), Mat.Size(1), mxCOMPLEX);
    mxComplexDouble *p = mxGetComplexDoubles(pMat);
    unsigned int Count = 0;
    for (unsigned int n = 0; n < Mat.Size(1); n++) {
        for (unsigned int m = 0; m < Mat.Size(0); m++) {
            (p + Count)->real = Mat(m, n).real();
            (p + Count)->imag = Mat(m, n).imag();
            Count++;
        }
    }
    writeChecked(pMatOut, VarName, pMat);
    matClose(pMatOut);
    mxDestroyArray(pMat);
}
