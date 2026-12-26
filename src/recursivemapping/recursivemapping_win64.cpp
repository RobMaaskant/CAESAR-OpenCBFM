// recursivemapping_win64.cpp : This file contains the 'main' function. Program execution begins and ends there.
//
#include "Matrix.h"
#include <iostream>
#include <sstream>
#include <mex.h>
#include <mat.h>

// -O3 -march=pentium-m -ffast-math -msse2 -mfpmath=sse,387

#include "../MatChecks.h"
using namespace std;

Matrix<double> PolygonNodes3D;
Matrix<unsigned int> TrianglesPerBlock;
Matrix<unsigned int> ConnectionTriangles;
Matrix<unsigned int> ConnectionTriangleIndices;

Matrix<double> LoadMatlabDoubleMatrix(const char *MatFileName, const char *VarName) {
    MATFile *pMatIn = openChecked(MatFileName, "r");

    mxArray *pData = readChecked(pMatIn, VarName);
    double *pValue = mxGetPr(pData);
    const mwSize *Dim = mxGetDimensions(pData);
    Matrix<double> Var(Dim[0], Dim[1]);
    unsigned int Count(0);
    for (unsigned int n = 0; n < *(Dim + 1); n++)
        for (unsigned int m = 0; m < *Dim; m++) {
            Var(m, n) = *(pValue + Count);
            Count++;
        }
    mxDestroyArray(pData);
    matClose(pMatIn);
    return Var;
}

Matrix<unsigned int> LoadMatlabUIntegerMatrix(const char *MatFileName, const char *VarName) {
    MATFile *pMatIn = openChecked(MatFileName, "r");

    mxArray *pData = readChecked(pMatIn, VarName);
    double *pValue = mxGetPr(pData);
    const mwSize *Dim = mxGetDimensions(pData);
    Matrix<unsigned int> Var(Dim[0], Dim[1]);
    unsigned int Count(0);
    for (unsigned int n = 0; n < *(Dim + 1); n++)
        for (unsigned int m = 0; m < *Dim; m++) {
            Var(m, n) = (unsigned int)(*(pValue + Count));
            Count++;
        }
    mxDestroyArray(pData);
    matClose(pMatIn);
    return Var;
}

void SaveMatlabUIntegerMatrix(const char *MatFileName, const char *VarName,
                              Matrix<unsigned int> &Mat) {
    MATFile *pMatOut = openChecked(MatFileName, "w");
    assert(pMatOut);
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

void MappingOfRWGsOnMesh(Matrix<unsigned int> &MappedRWGs, Matrix<unsigned int> &OriginalRWGs,
                         Matrix<double> &rOffset, const Matrix<unsigned int> &AllTri,
                         Matrix<double> &AllNodes, const Matrix<unsigned int> &SortIndex) {
    Matrix<double> MappedNodes(OriginalRWGs.NoOfRows * 4, 3);
    unsigned int Index1(0), Temp1, Temp2;
    for (unsigned int n = 0; n < 4; n++)
        for (unsigned int m = 0; m < OriginalRWGs.NoOfRows; m++) {
            Temp1 = Index1 * MappedNodes.NoOfCols;
            Temp2 = m * OriginalRWGs.NoOfCols + n;
            MappedNodes.A[Temp1] =
                AllNodes.A[OriginalRWGs.A[Temp2] * AllNodes.NoOfCols] + rOffset.A[0];
            MappedNodes.A[Temp1 + 1] =
                AllNodes.A[OriginalRWGs.A[Temp2] * AllNodes.NoOfCols + 1] + rOffset.A[1];
            MappedNodes.A[Temp1 + 2] =
                AllNodes.A[OriginalRWGs.A[Temp2] * AllNodes.NoOfCols + 2] + rOffset.A[2];
            Index1++;
        }
    Matrix<unsigned int> Index2;
    Matrix<unsigned int> Index3 = IsRowMember(MappedNodes, AllNodes, SortIndex, Index2, 1e-10);
    MappedRWGs = Reshape(Index2, Index2.NoOfRows / 4, 4);
    MappedRWGs.SetColumn(4, Matrix<unsigned int>(MappedRWGs.NoOfRows, 1));
    MappedRWGs.SetColumn(5, Matrix<unsigned int>(MappedRWGs.NoOfRows, 1));
    Matrix<unsigned int> Temp, Temp3, Temp4;
    for (unsigned int n = 0; n < MappedRWGs.NoOfRows; n++) {
        Temp1 = n * MappedRWGs.NoOfCols;
        Temp3 = ((AllTri == MappedRWGs.A[Temp1 + 1]) + (AllTri == MappedRWGs.A[Temp1 + 3]));
        Temp = ((AllTri == MappedRWGs.A[Temp1]) + Temp3);
        MappedRWGs.A[Temp1 + 4] = (Sum(Temp, 1).find(3, 1e-15));
        Temp = ((AllTri == MappedRWGs.A[Temp1 + 2]) + Temp3);
        MappedRWGs.A[Temp1 + 5] = (Sum(Temp, 1).find(3, 1e-15));
    }
}

void CopyLinesRecursively(const Matrix<double> &rOffsetGlobal, Matrix<unsigned int> &ConnectionRWGs,
                          Matrix<double> &rOffsetList, const Matrix<unsigned int> &EqualBlocks,
                          Matrix<unsigned int> &ConnectionRWGList,
                          const Matrix<double> &BlockArrayPositions, Matrix<double> &PolygonNodes3D,
                          const Matrix<unsigned int> &SortIndex,
                          Matrix<unsigned int> &TrianglesPerBlock,
                          const Matrix<unsigned int> &ConnectionTriangles,
                          Matrix<unsigned int> &ConnectionTriangleIndices) {
    Matrix<unsigned int> MainBlocks;
    Matrix<unsigned int> Temp(ConnectionRWGs.Size(0), 2);
    for (unsigned int n = 0; n < ConnectionRWGs.Size(0); n++)
        Temp(n, 0) = TrianglesPerBlock(ConnectionRWGs(n, 4), 0);
    for (unsigned int n = 0; n < ConnectionRWGs.Size(0); n++)
        Temp(n, 1) = TrianglesPerBlock(ConnectionRWGs(n, 5), 0);
    MainBlocks = Unique(Temp, 1e-10);
    unsigned int Index, Row;
    Matrix<unsigned int> BlocksToBeCopied;
    Matrix<double> rOffset, rOffsetGlobalNew;
    for (unsigned int n = 0; n < MainBlocks.Size(1); n++) {
        Index = EqualBlocks.find(MainBlocks(n), 1e-10);
        if (Index != (unsigned int)(-1)) {
            Row = (unsigned int)(floor((Index + 0.5) / EqualBlocks.Size(1)));
            BlocksToBeCopied = EqualBlocks.GetRow(Row);
            BlocksToBeCopied = Unique(BlocksToBeCopied, 1e-10);
            for (unsigned int m = 0; m < BlocksToBeCopied.Size(1); m++) {
                if (BlocksToBeCopied(m) != 0.0) {
                    rOffset = BlockArrayPositions.GetRow(BlocksToBeCopied(m) - 1) -
                              BlockArrayPositions.GetRow(MainBlocks(n) - 1);
                    rOffsetGlobalNew = rOffsetGlobal + rOffset;
                    if (!IsRowMember(rOffsetGlobalNew, rOffsetList, 1e-10)(0)) {
                        rOffsetList.SetRow(rOffsetList.Size(0), rOffsetGlobalNew);
                        Matrix<unsigned int> MappedRWGs;
                        MappingOfRWGsOnMesh(MappedRWGs, ConnectionRWGs, rOffset,
                                            ConnectionTriangles, PolygonNodes3D, SortIndex);
                        //for (unsigned int p=0; p<MappedRWGs.Size(0); p++)
                        //{
                        //  MappedRWGs(p,4)=ConnectionTriangleIndices(MappedRWGs(p,4));
                        //  MappedRWGs(p,5)=ConnectionTriangleIndices(MappedRWGs(p,5));
                        //}
                        for (unsigned int p = 0; p < MappedRWGs.Size(0); p++)
                            ConnectionRWGList.SetRow(ConnectionRWGList.Size(0),
                                                     MappedRWGs.GetRow(p));
                        CopyLinesRecursively(rOffsetGlobalNew, MappedRWGs, rOffsetList, EqualBlocks,
                                             ConnectionRWGList, BlockArrayPositions, PolygonNodes3D,
                                             SortIndex, TrianglesPerBlock, ConnectionTriangles,
                                             ConnectionTriangleIndices);
                    }
                }
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 2) {
        cerr << "Expected one MAT-file argument." << endl;
        return 2;
    } else {
        Matrix<double> PolygonNodes3D = LoadMatlabDoubleMatrix(argv[1], "ConnectionPolygonNodes3D");
        Matrix<unsigned int> TrianglesPerBlock =
            LoadMatlabUIntegerMatrix(argv[1], "ConnTrianglesPerBlock");
        Matrix<unsigned int> ConnectionTriangles =
            LoadMatlabUIntegerMatrix(argv[1], "ConnectionTriangles");
        Matrix<unsigned int> ConnectionTriangleIndices =
            LoadMatlabUIntegerMatrix(argv[1], "ConnectionTriangleIndices");
        Matrix<unsigned int> EqualBlocks = LoadMatlabUIntegerMatrix(argv[1], "EqualBlocks");
        Matrix<unsigned int> ConnectionRWGs = LoadMatlabUIntegerMatrix(argv[1], "ConnectionRWGs");
        Matrix<double> BlockArrayPositions = LoadMatlabDoubleMatrix(argv[1], "BlockArrayPositions");

        Matrix<double> rOffsetGlobal(1, 3);
        Matrix<double> rOffsetList(1, 3);

        --ConnectionTriangles;
        --ConnectionTriangleIndices;
        --ConnectionRWGs;

        Matrix<unsigned int> SortIndex =
            SortRows(PolygonNodes3D,
                     1e-10); // IsRowMember will work much faster for already sorted arrays !!

        CopyLinesRecursively(rOffsetGlobal, ConnectionRWGs, rOffsetList, EqualBlocks,
                             ConnectionRWGs, BlockArrayPositions, PolygonNodes3D, SortIndex,
                             TrianglesPerBlock, ConnectionTriangles, ConnectionTriangleIndices);

        ++ConnectionRWGs;

        SaveMatlabUIntegerMatrix("ConnectionRWGs.mat", "ConnectionRWGs", ConnectionRWGs);
    }
    return 0;
}
