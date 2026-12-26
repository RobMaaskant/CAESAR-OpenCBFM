// Optional output channel for one or two passes of the reduced block worker.
#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>

class BlockBuffer {
    HANDLE handle = nullptr;
    std::int64_t *header = nullptr;
    double *values = nullptr;
    size_t written = 0, capacity = 0;

    static void check(bool valid) {
        if (!valid) {
            std::cerr << "Shared impedance transfer failed." << std::endl;
            std::exit(EXIT_FAILURE);
        }
    }

  public:
    BlockBuffer() = default;
    BlockBuffer(const BlockBuffer &) = delete;
    BlockBuffer &operator=(const BlockBuffer &) = delete;

    ~BlockBuffer() {
        if (header)
            UnmapViewOfFile(header);
        if (handle)
            CloseHandle(handle);
    }

    void open(const mxArray *plan) {
        auto *name = mxGetField(plan, 0, "BufferName");
        if (!name)
            return;
        auto *bytes = mxGetField(plan, 0, "BufferBytes");
        char key[64] = {};
        check(mxIsChar(name) && mxGetString(name, key, sizeof(key)) == 0 &&
              std::string(key).compare(0, 9, "OpenCBFM_") == 0);
        check(bytes && mxIsDouble(bytes) && mxGetNumberOfElements(bytes) == 1);
        const double n = mxGetScalar(bytes);
        check(n > 8 && n < 2147483648.0);
        const size_t size = static_cast<size_t>(n);
        check(size == n && (size - 8) % 16 == 0);
        handle = OpenFileMappingA(FILE_MAP_WRITE, FALSE, key);
        check(handle != nullptr);
        header = static_cast<std::int64_t *>(MapViewOfFile(handle, FILE_MAP_WRITE, 0, 0, size));
        check(header != nullptr);
        *header = 0;
        values = reinterpret_cast<double *>(header + 1);
        capacity = (size - 8) / sizeof(double);
    }

    bool active() const {
        return header != nullptr;
    }

    void append(Matrix<Complex> &block) {
        for (unsigned j = 0; j < block.Size(1); ++j) {
            for (unsigned i = 0; i < block.Size(0); ++i) {
                check(written + 2 <= capacity);
                auto value = block(i, j);
                values[written++] = value.real();
                values[written++] = value.imag();
            }
        }
    }

    // Only signal a complete stream after all requested passes have run.
    void finish() {
        if (!active())
            return;
        check(written == capacity);
        *header = static_cast<std::int64_t>(written * sizeof(double));
    }
};
