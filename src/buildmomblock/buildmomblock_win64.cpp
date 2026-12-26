// buildmomblock_win64.cpp : This file contains the 'main' function. Program execution begins and ends there.
//

#include "BlockBatch.h"
#include "EMfunc.h"
#include <iostream>
#include <cstring>
#include <sstream>
#include <time.h>
#include "Complex.h"

// Keep strict floating-point semantics for OpenMoM EFIE reactions.
using namespace std;

double Freq;
double Mur;
double Mu;
double Epsr;
double Eps;
double Omega;
double k;
bool InfGND;
const Complex j(Complex(0, 1));

const double M_PI(3.141592653589793238462643);

// Set once before launching the assembly threads.
bool reciprocalQuadrature = false;

int main(int argc, char **argv) {
    reciprocalQuadrature = argc == 3 && std::strcmp(argv[2], "--reciprocal") == 0;
    if (argc != 2 && !reciprocalQuadrature) {
        cerr << "Expected a MAT file and optional --reciprocal." << endl;
        return 2;
    } else {
        SimData EMSimData(argv[1]);
        Mu = Mu0 * Mur;
        Eps = Eps0 * Epsr;
        Omega = 2.0 * M_PI * Freq;
        k = Omega * sqrt(Mu * Eps);
        ostringstream FileName;
        clock_t Start, Stop;
        Matrix<Complex> U, V;
        Matrix<Complex> ZIBC;
        unsigned int NoOfImages(EMSimData.ImageOffsetPositions.Size(0));
        unsigned int NoOfObservationRWGs;
        unsigned int NoOfSourceRWGs;
        unsigned int Count(0);
        Complex PhaseFactor(1, 0);
        if (EMSimData.MLCBFM)
            NoOfImages = 0;
        if (EMSimData.CBFMethod) {
            BlockBatch batch(argv[1], EMSimData.NoOfUpperTriMoMBlocks, EMSimData.rwgCount);
            Matrix<unsigned int> SizeListZBlockReduced(EMSimData.NoOfUpperTriMoMBlocks, 2);

            // No translated images or independent lower pass are needed for
            // reciprocal finite arrays. Exploit independence across each page.
            if (batch.active() && !NoOfImages && EMSimData.CompressBlocks &&
                EMSimData.UseSymmetryReducedMoMMatrix) {
                const auto &mesh = EMSimData.GetRWGList();
                batch.fillPages(SizeListZBlockReduced,
                                [&mesh](const vector<unsigned> &obs, const vector<unsigned> &source,
                                        Matrix<Complex> test, const Matrix<Complex> &basis,
                                        bool overlap, double tolerance, Matrix<Complex> &result) {
                                    Matrix<Complex> u, v, unused;
                                    if (overlap)
                                        tolerance = 0.0;
                                    BuildImpedanceMatrixBlockACA(obs, source, mesh, tolerance, u, v,
                                                                 false, false, unused);
                                    if (tolerance > 0.0)
                                        result = Trans(test) * (u * (v * basis));
                                    else
                                        result = Trans(test) * u * basis;
                                });
                batch.finish();
                EMSimData.SaveMatrix("./BlockAndPolygonData.mat", "SizeListZBlockReduced",
                                     SizeListZBlockReduced);
                return 0;
            }

            Matrix<Complex> ZBlock;
            vector<unsigned int> SourceRWGs;
            vector<unsigned int> ObservationRWGs;
            unsigned int Loop;
            EMSimData.UseSymmetryReducedMoMMatrix ? Loop = 1 : Loop = 2;
            for (unsigned int SymmLoop(0); SymmLoop < Loop;
                 SymmLoop++) { // SymmLoop=0 => only upper triangular blocks
                for (unsigned int n(0); n < EMSimData.NoOfUpperTriMoMBlocks; n++) {
                    FileName.str("");
                    FileName << "RWGsBlock" << n + 1 << ".mat";
                    if (batch.active())
                        batch.select(n, EMSimData);
                    else
                        EMSimData.LoadRWGsBlockData(FileName.str().c_str());
                    if ((!EMSimData.SelfBlock) ||
                        (SymmLoop != 1)) { // Lower triangular block fill should exclude diagonal
                        Count++;
                        if (SymmLoop == 0) {
                            SourceRWGs = EMSimData.GetSourceRWGs();
                            ObservationRWGs = EMSimData.GetObservationRWGs();
                        } else // For the independent lower pass, swap source and observation
                        {
                            SourceRWGs = EMSimData.GetObservationRWGs();
                            ObservationRWGs = EMSimData.GetSourceRWGs();
                            Matrix<Complex> Temp = EMSimData.Jobservation;
                            EMSimData.Jobservation = EMSimData.Jsource;
                            EMSimData.Jsource = Temp;
                        }
                        NoOfSourceRWGs = SourceRWGs.size();
                        if ((EMSimData.CompressBlocks) &&
                            ((EMSimData.Jsource.Size(1)) && (EMSimData.Jobservation.Size(1))))
                            EMSimData.ZBlock = Matrix<Complex>(EMSimData.Jobservation.Size(1),
                                                               EMSimData.Jsource.Size(1));
                        else if ((EMSimData.Jsource.Size(1)) && (EMSimData.Jobservation.Size(1)))
                            EMSimData.ZBlock =
                                Matrix<Complex>(ObservationRWGs.size(), SourceRWGs.size());
                        else if (EMSimData.Jsource.Size(1))
                            EMSimData.ZBlock =
                                Matrix<Complex>(ObservationRWGs.size(), EMSimData.Jsource.Size(1));
                        else
                            EMSimData.ZBlock =
                                Matrix<Complex>(EMSimData.Jobservation.Size(1), SourceRWGs.size());
                        Start = clock();
                        PhaseFactor = Complex(1, 0);
                        for (unsigned int m = 0; m <= NoOfImages; m++) {
                            if (m > 0) { // Computing contribution of images
                                for (unsigned int i(0); i < NoOfSourceRWGs; i++)
                                    SourceRWGs[i] +=
                                        EMSimData
                                            .NoOfUnitCellRWGs; // Move source RWGs to next image
                                PhaseFactor = std::polar(
                                    1.0,
                                    -k * (EMSimData.ImageOffsetPositions(m - 1, 0) *
                                              sin(EMSimData.ThetaScan) * cos(EMSimData.PhiScan) +
                                          EMSimData.ImageOffsetPositions(m - 1, 1) *
                                              sin(EMSimData.ThetaScan) * sin(EMSimData.PhiScan) +
                                          EMSimData.ImageOffsetPositions(m - 1, 2) *
                                              cos(EMSimData.ThetaScan)));
                            }
                            if ((EMSimData.OverlappingBlocks) && (m == 0))
                                BuildImpedanceMatrixBlockACA(
                                    ObservationRWGs, SourceRWGs, EMSimData.GetRWGList(), 0.0,
                                    ZBlock, V, false, false,
                                    ZIBC); //Matrix can be non-square, so don't use symmetry
                            else if (((EMSimData.UseACA) || (m > 0)) &&
                                     (EMSimData.TolACA >
                                      0.0)) // ACA is also used for nearby image !!
                                BuildImpedanceMatrixBlockACA(
                                    ObservationRWGs, SourceRWGs, EMSimData.GetRWGList(),
                                    EMSimData.TolACA, U, V, false, false, ZIBC);
                            else
                                BuildImpedanceMatrixBlockACA(ObservationRWGs, SourceRWGs,
                                                             EMSimData.GetRWGList(), 0.0, U, V,
                                                             false, false, ZIBC);
                            if (EMSimData.CompressBlocks)
                                if ((EMSimData.OverlappingBlocks) && (m == 0)) {
                                    if ((EMSimData.Jsource.Size(1)) &&
                                        (EMSimData.Jobservation.Size(1)))
                                        EMSimData.ZBlock += Trans(EMSimData.Jobservation) * ZBlock *
                                                            EMSimData.Jsource * PhaseFactor;
                                    else if (EMSimData.Jsource.Size(1))
                                        EMSimData.ZBlock +=
                                            ZBlock *
                                            EMSimData
                                                .Jsource; // Jobservation=eye(...) , i.e., connection RWGs
                                    else
                                        EMSimData.ZBlock +=
                                            Trans(EMSimData.Jobservation) *
                                            ZBlock; // Jsource=eye(...) , i.e., connection RWGs
                                } else if (((EMSimData.UseACA) || (m > 0)) &&
                                           (EMSimData.TolACA > 0.0))
                                    EMSimData.ZBlock += (Trans(EMSimData.Jobservation) *
                                                         (U * (V * EMSimData.Jsource))) *
                                                        PhaseFactor;
                                else
                                    EMSimData.ZBlock += Trans(EMSimData.Jobservation) * U *
                                                        EMSimData.Jsource * PhaseFactor;
                            else if ((!EMSimData.OverlappingBlocks) &&
                                     (m > 0)) // NEEDS TO BE TESTED !!
                                if ((!EMSimData.UseACA) || (EMSimData.TolACA == 0.0))
                                    EMSimData.ZBlock += U * PhaseFactor;
                                else
                                    EMSimData.ZBlock += U * V * PhaseFactor;
                        }
                        Stop = clock();
                        if (SymmLoop == 0) {
                            if (!batch.active() || Count % 250 == 0 ||
                                Count == EMSimData.TotNoOfMoMBlocks)
                                cout << "Construction of (reduced) upper triangular MoM block "
                                     << Count << "/" << EMSimData.TotNoOfMoMBlocks << ", done in "
                                     << ((double)(Stop - Start)) / CLOCKS_PER_SEC << " sec" << endl;
                            FileName.str("");
                            FileName << "Z" << n + 1 << ".mat";
                            if (!batch.active())
                                EMSimData.SaveMatrix(FileName.str().c_str(), "ZBlockReduced",
                                                     EMSimData.ZBlock);
                            SizeListZBlockReduced(n, 0) = EMSimData.ZBlock.Size(0);
                            SizeListZBlockReduced(n, 1) = EMSimData.ZBlock.Size(1);
                        } else {
                            if (!batch.active() || Count % 250 == 0 ||
                                Count == EMSimData.TotNoOfMoMBlocks)
                                cout << "Construction of (reduced) lower triangular MoM block "
                                     << Count << "/" << EMSimData.TotNoOfMoMBlocks << ", done in "
                                     << ((double)(Stop - Start)) / CLOCKS_PER_SEC << " sec" << endl;
                            FileName.str("");
                            FileName << "Zr" << n + 1 << ".mat";
                            if (!batch.active())
                                EMSimData.SaveMatrix(FileName.str().c_str(), "ZBlockReducedr",
                                                     EMSimData.ZBlock);
                        }
                    }
                    if (batch.active()) {
                        bool skip = SymmLoop == 1 && EMSimData.SelfBlock;
                        batch.store(n, SymmLoop, skip ? nullptr : &EMSimData.ZBlock);
                    }
                }
                // MATLAB consumes the dimension table only after the upper pass.
                if (SymmLoop == 0 && EMSimData.NoOfUpperTriMoMBlocks != 0)
                    EMSimData.SaveMatrix("./BlockAndPolygonData.mat", "SizeListZBlockReduced",
                                         SizeListZBlockReduced);
            }
            batch.finish();
        } else {
            EMSimData.LoadRWGsBlockData("RWGsBlock1.mat");
            vector<unsigned int> ObservationRWGs = EMSimData.GetObservationRWGs();
            vector<unsigned int> SourceRWGs = EMSimData.GetSourceRWGs();
            NoOfObservationRWGs = ObservationRWGs.size();
            NoOfSourceRWGs = SourceRWGs.size();
            Matrix<Complex> Z(NoOfObservationRWGs, NoOfSourceRWGs);
            Start = clock();
            for (unsigned int m = 0; m <= NoOfImages; m++) {
                if (m > 0) { // Computing contribution of images
                    for (unsigned int i = 0; i < NoOfSourceRWGs; i++)
                        SourceRWGs[i] += NoOfSourceRWGs; // Move source RWGs to next image
                    PhaseFactor = std::polar(
                        1.0,
                        -k * (EMSimData.ImageOffsetPositions(m - 1, 0) * sin(EMSimData.ThetaScan) *
                                  cos(EMSimData.PhiScan) +
                              EMSimData.ImageOffsetPositions(m - 1, 1) * sin(EMSimData.ThetaScan) *
                                  sin(EMSimData.PhiScan) +
                              EMSimData.ImageOffsetPositions(m - 1, 2) * cos(EMSimData.ThetaScan)));
                }
                if ((EMSimData.TolACA == 0.0) || ((m == 0) && (NoOfImages > 0))) {
                    BuildImpedanceMatrixBlockACA(
                        ObservationRWGs, SourceRWGs, EMSimData.GetRWGList(), 0.0, Z, V, false,
                        EMSimData.RadiationEfficiency,
                        ZIBC); // NO SYMMETRY !, otherwise monopole example goes wrong
                    if (NoOfImages)
                        Z *= PhaseFactor;
                } else {
                    BuildImpedanceMatrixBlockACA(ObservationRWGs, SourceRWGs,
                                                 EMSimData.GetRWGList(), EMSimData.TolACA, U, V,
                                                 false, false, ZIBC);
                    Z += U * V * PhaseFactor;
                }
            }
            Stop = clock();
            EMSimData.SaveMatrix("Z1.mat", "ZBlock", Z);
            Matrix<double> FillTime(1, 1);
            FillTime(0, 0) = (Stop - Start) / (double)(CLOCKS_PER_SEC);
            EMSimData.SaveMatrix("Z1.mat", "FillTime", FillTime);
            if (EMSimData.RadiationEfficiency)
                EMSimData.SaveMatrix("ZIBC.mat", "ZIBC", ZIBC);
        }
    }
    return 0;
}
