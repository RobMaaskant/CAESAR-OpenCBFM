#pragma once
#include <mat.h>
#include <cstdlib>
#include <iostream>

// MAT files are internal solver artifacts. Stop on a missing dependency
// before dereferencing data or reusing an output from a previous block.
inline MATFile *openChecked(const char *path, const char *mode) {
    MATFile *file = matOpen(path, mode);
    if (!file) {
        std::cerr << "Cannot open " << path << " in mode " << mode << std::endl;
        std::exit(EXIT_FAILURE);
    }
    return file;
}

inline mxArray *readChecked(MATFile *file, const char *key) {
    mxArray *array = matGetVariable(file, key);
    if (!array) {
        std::cerr << "Missing MAT variable " << key << std::endl;
        std::exit(EXIT_FAILURE);
    }
    return array;
}

inline void writeChecked(MATFile *file, const char *key, mxArray *array) {
    if (matPutVariable(file, key, array) != 0) {
        std::cerr << "Cannot save MAT variable " << key << std::endl;
        std::exit(EXIT_FAILURE);
    }
}
