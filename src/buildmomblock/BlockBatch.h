// Compact transfer of CBF block requests between MATLAB and the native fill.
#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include "MatlabIO.h"
#include "BlockBuffer.h"
#include "../MatChecks.h"
#include <algorithm>
#include <atomic>
#include <future>
#include <thread>
#include <string>

class BlockBatch {
    BlockBuffer transfer;
    mxArray *plan = nullptr;
    mxArray *results = nullptr;
    const unsigned *pairs = nullptr;
    unsigned count = 0, pageSize = 0;
    double tolerance = 0;
    vector<vector<unsigned>> edges;
    vector<Matrix<Complex>> basis;
    vector<unsigned> types;

    static void require(bool valid, const char *message) {
        if (!valid) {
            cerr << "Block plan: " << message << endl;
            exit(EXIT_FAILURE);
        }
    }

    mxArray *field(const char *key) const {
        mxArray *item = mxGetField(plan, 0, key);
        require(item != nullptr, key);
        return item;
    }

    static const unsigned *integers(mxArray *a) {
        require(a && mxIsUint32(a) && !mxIsEmpty(a), "expected nonempty uint32 array");
        return static_cast<const unsigned *>(mxGetData(a));
    }

    static void readBasis(mxArray *a, Matrix<Complex> &out) {
        require(a && mxIsDouble(a) && !mxIsSparse(a) && !mxIsEmpty(a), "invalid basis");
        out = Matrix<Complex>(mxGetM(a), mxGetN(a));
        const auto *z = mxIsComplex(a) ? mxGetComplexDoubles(a) : nullptr;
        const double *x = z ? nullptr : mxGetDoubles(a);
        for (unsigned j = 0; j < out.Size(1); ++j)
            for (unsigned i = 0; i < out.Size(0); ++i) {
                size_t k = j * mxGetM(a) + i;
                out(i, j) = z ? Complex(z[k].real, z[k].imag) : Complex(x[k], 0);
            }
    }

  public:
    BlockBatch(const char *path, unsigned n, unsigned rwgCount) : count(n) {
        MATFile *input = openChecked(path, "r");
        plan = matGetVariable(input, "BlockPlan");
        matClose(input);
        if (!plan)
            return;
        require(mxIsStruct(plan) && mxGetNumberOfElements(plan) == 1, "invalid header");
        transfer.open(plan);
        auto *requests = field("Pairs");
        pairs = integers(requests);
        require(mxGetM(requests) == 4 && mxGetN(requests) == count, "invalid pair count");
        tolerance = mxGetScalar(field("Tolerance"));
        pageSize = *integers(field("PageSize"));
        require(pageSize > 0 && pageSize <= 512, "invalid page size");

        auto *modes = field("Basis");
        auto *maps = field("Indices");
        auto *ids = field("Type");
        require(mxIsCell(modes) && mxIsCell(maps), "missing basis or indices");
        basis.resize(mxGetNumberOfElements(modes));
        for (unsigned i = 0; i < basis.size(); ++i)
            readBasis(mxGetCell(modes, i), basis[i]);

        edges.resize(mxGetNumberOfElements(maps));
        require(mxGetNumberOfElements(ids) == edges.size(), "invalid type count");
        auto *id = integers(ids);
        for (unsigned i = 0; i < edges.size(); ++i) {
            require(id[i] > 0 && id[i] <= basis.size(), "invalid basis index");
            types.push_back(id[i] - 1);
            auto *indices = mxGetCell(maps, i);
            const auto *p = integers(indices);
            size_t length = mxGetNumberOfElements(indices);
            require(length == basis[types[i]].Size(0), "basis and map sizes differ");
            edges[i].reserve(length);
            for (size_t j = 0; j < length; ++j) {
                require(p[j] > 0 && p[j] <= rwgCount, "invalid RWG index");
                edges[i].push_back(p[j] - 1);
            }
        }
    }

    BlockBatch(const BlockBatch &) = delete;
    BlockBatch &operator=(const BlockBatch &) = delete;
    ~BlockBatch() {
        if (plan)
            mxDestroyArray(plan);
        if (results)
            mxDestroyArray(results);
    }
    bool active() const {
        return plan != nullptr;
    }

    void select(unsigned n, SimData &data) const {
        const auto *p = pairs + 4 * n;
        const unsigned row = p[0] - 1, col = p[1] - 1;
        require(row < edges.size() && col < edges.size(), "invalid block index");
        data.ObservationRWGs = edges[row];
        data.SourceRWGs = edges[col];
        data.Jobservation = basis[types[row]];
        data.Jsource = basis[types[col]];
        data.SelfBlock = row == col;
        data.OverlappingBlocks = p[2] != 0;
        data.UseACA = p[3] != 0;
        data.TolACA = tolerance;
    }

    // Only the owning thread handles MAT files. Each task reads immutable
    // geometry and computes its own independent interaction in the same order
    // as the serial worker. Output slots are written in block-number order.
    template <class Compute> void fillPages(Matrix<unsigned> &sizes, Compute compute) {
        const auto limit = threadLimit();
        for (unsigned first = 0; first < count; first += pageSize) {
            unsigned width = (std::min)(count - first, pageSize);
            vector<Matrix<Complex>> output(width);
            std::atomic<unsigned> next{0};
            auto fill = [&] {
                for (;;) {
                    unsigned j = next++;
                    if (j >= width)
                        break;
                    const auto *p = pairs + 4 * (first + j);
                    unsigned row = p[0] - 1, col = p[1] - 1;
                    require(row < edges.size() && col < edges.size(), "invalid interaction");
                    compute(edges[row], edges[col], basis[types[row]], basis[types[col]], p[2] != 0,
                            p[3] ? tolerance : 0.0, output[j]);
                }
            };
            vector<std::future<void>> tasks;
            for (unsigned t = 1; t < (std::min)(width, limit); ++t)
                tasks.push_back(std::async(std::launch::async, fill));
            fill();
            for (auto &task : tasks)
                task.get();
            for (unsigned j = 0; j < width; ++j) {
                sizes(first + j, 0) = output[j].Size(0);
                sizes(first + j, 1) = output[j].Size(1);
                store(first + j, 0, &output[j]);
            }
            cout << "Reduced interactions " << first + width << "/" << count << endl;
        }
    }

    static unsigned threadLimit() {
        // Cap simultaneous dense near-field allocations on desktop machines.
        unsigned limit = (std::min)(4u, (std::max)(1u, std::thread::hardware_concurrency()));
        if (const char *setting = std::getenv("CBFM_THREADS")) {
            int requested = std::atoi(setting);
            if (requested > 0)
                limit = (std::min)(limit, static_cast<unsigned>(requested));
        }
        return limit;
    }

    void finish() {
        transfer.finish();
    }

    // Lower passes skip diagonal blocks, so flush even when the last slot is empty.
    void store(unsigned n, unsigned pass, Matrix<Complex> *block) {
        if (transfer.active()) {
            if (block)
                transfer.append(*block);
            return;
        }
        if (!results)
            results = mxCreateCellMatrix(pageSize, 1);
        if (block) {
            auto *a = mxCreateDoubleMatrix(block->Size(0), block->Size(1), mxCOMPLEX);
            auto *z = mxGetComplexDoubles(a);
            for (unsigned j = 0; j < block->Size(1); ++j)
                for (unsigned i = 0; i < block->Size(0); ++i) {
                    auto value = (*block)(i, j);
                    z->real = value.real();
                    z->imag = value.imag();
                    ++z;
                }
            mxSetCell(results, n % pageSize, a);
        }
        if ((n + 1) % pageSize && n + 1 != count)
            return;
        string name = string(pass ? "Lower" : "Upper") + to_string(n / pageSize + 1) + ".mat";
        MATFile *file = openChecked(name.c_str(), "w");
        writeChecked(file, "Blocks", results);
        require(matClose(file) == 0, "could not close page");
        mxDestroyArray(results);
        results = nullptr;
    }
};
