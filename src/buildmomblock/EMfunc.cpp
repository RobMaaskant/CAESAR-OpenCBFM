#include "EMfunc.h"

void BuildImpedanceMatrixBlock(const vector<unsigned int> &ObservationRWGs,
                               const vector<unsigned int> &SourceRWGs, const RWGList &RWGs,
                               Matrix<Complex> &ZMoM, bool UseMoMBlockSymmetry,
                               bool RadiationEfficiency, Matrix<Complex> &ZIBC) {
    unsigned int M(ObservationRWGs.size());
    unsigned int N(SourceRWGs.size());
    Matrix<Complex> Z(M, N);
    Matrix<Complex> Zibc;
    unsigned int count(0);
    if (RadiationEfficiency)
        Zibc = Matrix<Complex>(5 * M, 3);
    Matrix<Complex> ZPEC_ZIBC(1, 2);
    if (UseMoMBlockSymmetry) {
        for (unsigned int m(0); m < M; m++)
            for (unsigned int n(m); n < N; n++) {
                ZPEC_ZIBC = RWGs[ObservationRWGs[m]] * RWGs[SourceRWGs[n]];
                Z(m, n) = ZPEC_ZIBC(0, 0) - ZPEC_ZIBC(0, 1);
                Z(n, m) = Z(m, n);
                if (RadiationEfficiency) {
                    if (abs(ZPEC_ZIBC(0, 1)) > 0) {
                        Zibc(count, 0) = m + 1;
                        Zibc(count, 1) = n + 1;
                        Zibc(count, 2) = ZPEC_ZIBC(0, 1);
                        count++;
                    }
                }
            }
    } else {
        for (unsigned int m(0); m < M; m++)
            for (unsigned int n(0); n < N; n++) {
                ZPEC_ZIBC = RWGs[ObservationRWGs[m]] * RWGs[SourceRWGs[n]];
                Z(m, n) = ZPEC_ZIBC(0, 0) - ZPEC_ZIBC(0, 1);
                if (RadiationEfficiency) {
                    if (abs(ZPEC_ZIBC(0, 1)) > 0) {
                        Zibc(count, 0) = m + 1;
                        Zibc(count, 1) = n + 1;
                        Zibc(count, 2) = ZPEC_ZIBC(0, 1);
                        count++;
                    }
                }
            }
    }
    ZMoM = Z;
    ZIBC = Zibc;
}

void BuildImpedanceMatrixBlockACA(const vector<unsigned int> &ObservationRWGs,
                                  const vector<unsigned int> &SourceRWGs, const RWGList &RWGs,
                                  const double &TolACA, Matrix<Complex> &U, Matrix<Complex> &V,
                                  bool UseMoMBlockSymmetry, bool RadiationEfficiency,
                                  Matrix<Complex> &ZIBC) {
    if (TolACA == 0.0) // Compute impedance matrix without ACA for TolACA=0
        BuildImpedanceMatrixBlock(ObservationRWGs, SourceRWGs, RWGs, U, UseMoMBlockSymmetry,
                                  RadiationEfficiency, ZIBC);
    else {
        unsigned int M(ObservationRWGs.size());
        unsigned int N(SourceRWGs.size());
        Matrix<unsigned int> Row(5);
        Row(0) = 0;
        vector<unsigned int> ObservationRWG;
        ObservationRWG.push_back(ObservationRWGs[Row(0)]);
        Matrix<Complex> v(5, N);
        Matrix<Complex> TempVec;
        BuildImpedanceMatrixBlock(ObservationRWG, SourceRWGs, RWGs, TempVec, false, false, ZIBC);
        v.SetRow(0, TempVec);
        Matrix<Complex> Rapprox(M, N);
        Rapprox.SetRow(0, v);
        unsigned int MaxIndex;
        Complex MaxValue(v.GetMax(MaxIndex));
        v = v / MaxValue;
        vector<unsigned int> SourceRWG;
        Matrix<unsigned int> Col(5);
        Col(0) = MaxIndex;
        SourceRWG.push_back(SourceRWGs[Col(0)]);
        Matrix<Complex> u(M, 5);
        BuildImpedanceMatrixBlock(ObservationRWGs, SourceRWG, RWGs, TempVec, false, false, ZIBC);
        u.SetColumn(0, TempVec);
        Rapprox.SetColumn(Col(0), u);
        double ZBlockNorm(u.MatrixNorm() * v.MatrixNorm());
        ZBlockNorm = ZBlockNorm * ZBlockNorm;
        double uv(ZBlockNorm);
        unsigned int n(0);
        unsigned int Count;
        Matrix<unsigned int> Index;
        Matrix<Complex> Temp, un, vn;
        while (sqrt(uv) * TolACA > sqrt(ZBlockNorm)) {
            Index = Rapprox.GetColumn(Col(n)).absMat().Sort();
            Count = 0;
            while (Row.find(Index(Count), 1e-15) !=
                   -1) // find row that was not taken yet to build Zblock
                Count += 1;
            n += 1;
            Row(n) = Index(Count);
            ObservationRWG[0] = ObservationRWGs[Row(n)];
            BuildImpedanceMatrixBlock(ObservationRWG, SourceRWGs, RWGs, TempVec, false, false,
                                      ZIBC);
            Temp = u.GetRow(Row(n));
            for (unsigned int ColNo(0); ColNo < N; ColNo++)
                Rapprox(Row(n), ColNo) = TempVec(0, ColNo) - (Temp * v.GetColumn(ColNo))(0, 0);
            Index = Rapprox.GetRow(Row(n)).absMat().Sort();
            Count = 0;
            while (Col.find(Index(Count), 1e-15) !=
                   -1) // find column that was not taken yet to build Zblock
                Count += 1;
            Col(n) = Index(Count);
            Temp = v.GetColumn(Col(n));
            v.SetRow(n, Rapprox.GetRow(Row(n)) / Rapprox(Row(n), Col(n)));
            SourceRWG[0] = SourceRWGs[Col(n)];
            BuildImpedanceMatrixBlock(ObservationRWGs, SourceRWG, RWGs, TempVec, false, false,
                                      ZIBC);
            for (unsigned int RowNo(0); RowNo < M; RowNo++)
                Rapprox(RowNo, Col(n)) = TempVec(RowNo, 0) - (u.GetRow(RowNo) * Temp)(0, 0);
            u.SetColumn(n, Rapprox.GetColumn(Col(n)));
            un = u.GetColumn(n);
            un = Trans(un);
            vn = v.GetRow(n);
            vn = Trans(vn);
            for (unsigned int i(0); i < n; i++) {
                ZBlockNorm = ZBlockNorm + 2 * ((un * u.GetColumn(i)).MatrixNorm() *
                                               (v.GetRow(i) * vn).MatrixNorm());
            }
            uv = un.MatrixNorm() * vn.MatrixNorm();
            uv = uv * uv;
            ZBlockNorm = ZBlockNorm + uv;
        }
        U = u;
        V = v;
    }
}
