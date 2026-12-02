// Dense MATLAB column-major conversions for the NGSolve boundary.

std::vector<double> RealMatrix(const mxArray* value, std::size_t& rows,
                               std::size_t& cols, const char* name) {
    if ((!mxIsDouble(value) || mxIsSparse(value)) || mxIsComplex(value) || mxGetNumberOfDimensions(value) != 2)
        BadArgument(std::string(name) + " must be a real double matrix");
    rows = mxGetM(value);
    cols = mxGetN(value);
    return radia::matlab::read_row_major(value);
}

std::vector<Complex> ComplexMatrix(const mxArray* value, std::size_t& rows,
                                   std::size_t& cols, const char* name) {
    if ((!mxIsDouble(value) || mxIsSparse(value)) || mxGetNumberOfDimensions(value) != 2)
        BadArgument(std::string(name) + " must be a double matrix");
    rows = mxGetM(value);
    cols = mxGetN(value);
    std::vector<Complex> result(rows * cols);
    if (mxIsComplex(value)) {
        const mxComplexDouble* data = mxGetComplexDoubles(value);
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t j = 0; j < cols; ++j) {
                const auto& item = data[i + j * rows];
                result[i * cols + j] = Complex(item.real, item.imag);
            }
    } else {
        const double* data = mxGetDoubles(value);
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t j = 0; j < cols; ++j)
                result[i * cols + j] = Complex(data[i + j * rows], 0.0);
    }
    return result;
}

mxArray* RealMatrixOutput(const std::vector<double>& values,
                          std::size_t rows, std::size_t cols) {
    mxArray* result = mxCreateDoubleMatrix(rows, cols, mxREAL);
    radia::matlab::write_row_major(values, result);
    return result;
}

mxArray* ComplexMatrixOutput(const std::vector<Complex>& values,
                             std::size_t rows, std::size_t cols) {
    mxArray* result = mxCreateDoubleMatrix(rows, cols, mxCOMPLEX);
    mxComplexDouble* data = mxGetComplexDoubles(result);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) {
            const Complex value = values[i * cols + j];
            data[i + j * rows].real = value.real();
            data[i + j * rows].imag = value.imag();
        }
    return result;
}

template <typename Index = int>
std::vector<Index> IntegerMatrix(const mxArray* value, std::size_t& rows,
                               std::size_t& cols, const char* name) {
    if (mxGetNumberOfDimensions(value) != 2 || mxIsSparse(value))
        BadArgument(std::string(name) + " must be a dense two-dimensional integer matrix");
    rows = mxGetM(value);
    cols = mxGetN(value);
    std::vector<Index> result(rows * cols);
    if constexpr (std::is_same_v<Index, std::int64_t>) {
        if (mxIsInt64(value) && !mxIsComplex(value)) {
            const auto* data = mxGetInt64s(value);
            for (std::size_t i = 0; i < rows; ++i)
                for (std::size_t j = 0; j < cols; ++j)
                    result[i * cols + j] = data[i + j * rows];
            return result;
        }
    }
    if (mxIsInt32(value) && !mxIsComplex(value)) {
        const auto* data = static_cast<const std::int32_t*>(mxGetData(value));
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t j = 0; j < cols; ++j)
                result[i * cols + j] = data[i + j * rows];
        return result;
    }
    if (!mxIsDouble(value) || mxIsComplex(value) || mxIsSparse(value))
        BadArgument(std::string(name) + " must be int32 or real double");
    const double* data = mxGetDoubles(value);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) {
            const double item = data[i + j * rows];
            if (!std::isfinite(item) || item != std::floor(item) ||
                item < static_cast<double>(std::numeric_limits<int>::min()) ||
                item > static_cast<double>(std::numeric_limits<int>::max()))
                BadArgument(std::string(name) + " must contain integer values");
            result[i * cols + j] = static_cast<int>(item);
        }
    return result;
}

std::vector<double> RealTensor3(const mxArray* value, std::size_t& dim0,
                                std::size_t& dim1, std::size_t& dim2,
                                const char* name) {
    if (!mxIsDouble(value) || mxIsComplex(value) ||
        mxGetNumberOfDimensions(value) != 3)
        BadArgument(std::string(name) + " must be a real three-dimensional array");
    const mwSize* dims = mxGetDimensions(value);
    dim0 = static_cast<std::size_t>(dims[0]);
    dim1 = static_cast<std::size_t>(dims[1]);
    dim2 = static_cast<std::size_t>(dims[2]);
    const double* data = mxGetDoubles(value);
    std::vector<double> result(dim0 * dim1 * dim2);
    for (std::size_t i = 0; i < dim0; ++i)
        for (std::size_t j = 0; j < dim1; ++j)
            for (std::size_t k = 0; k < dim2; ++k)
                result[(i * dim1 + j) * dim2 + k] =
                    data[i + dim0 * (j + dim1 * k)];
    return result;
}

std::vector<double> RealTensor4(const mxArray* value, std::size_t& dim0,
                                std::size_t& dim1, std::size_t& dim2,
                                std::size_t& dim3, const char* name) {
    if (!mxIsDouble(value) || mxIsComplex(value) ||
        mxGetNumberOfDimensions(value) != 4)
        BadArgument(std::string(name) + " must be a real four-dimensional array");
    const mwSize* dims = mxGetDimensions(value);
    dim0 = static_cast<std::size_t>(dims[0]);
    dim1 = static_cast<std::size_t>(dims[1]);
    dim2 = static_cast<std::size_t>(dims[2]);
    dim3 = static_cast<std::size_t>(dims[3]);
    const double* data = mxGetDoubles(value);
    std::vector<double> result(dim0 * dim1 * dim2 * dim3);
    for (std::size_t i = 0; i < dim0; ++i)
        for (std::size_t j = 0; j < dim1; ++j)
            for (std::size_t k = 0; k < dim2; ++k)
                for (std::size_t l = 0; l < dim3; ++l)
                    result[((i * dim1 + j) * dim2 + k) * dim3 + l] =
                        data[i + dim0 * (j + dim1 * (k + dim2 * l))];
    return result;
}

mxArray* RealTensor3Output(const std::vector<double>& values,
                           std::size_t dim0, std::size_t dim1,
                           std::size_t dim2) {
    const mwSize dims[] = {static_cast<mwSize>(dim0),
                           static_cast<mwSize>(dim1),
                           static_cast<mwSize>(dim2)};
    mxArray* result = mxCreateNumericArray(3, dims, mxDOUBLE_CLASS, mxREAL);
    double* data = mxGetDoubles(result);
    for (std::size_t i = 0; i < dim0; ++i)
        for (std::size_t j = 0; j < dim1; ++j)
            for (std::size_t k = 0; k < dim2; ++k)
                data[i + dim0 * (j + dim1 * k)] =
                    values[(i * dim1 + j) * dim2 + k];
    return result;
}
