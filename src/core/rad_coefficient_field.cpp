/*-------------------------------------------------------------------------
*
* File name:      radcffld.cpp
*
* Project:        RADIA
*
* Description:    CoefficientFunction-based background field source
*                 (Python callback support)
*
* First release:  2025
*
*-------------------------------------------------------------------------*/

#include "rad_coefficient_field.h"
#include "rad_exception.h"
#include "rad_application.h"
#include "rad_io_buffer.h"
#include "radentry.h"
#include <bit>
#include <cstdint>
#include <memory>
#include <string>

#include <Python.h>

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

radTCoefficientFunctionFieldSource::radTCoefficientFunctionFieldSource(PyObject* callback)
	: cf_callback(callback)
{
	if(cf_callback) {
		Py_INCREF(cf_callback);
	}
}

//-------------------------------------------------------------------------

radTCoefficientFunctionFieldSource::radTCoefficientFunctionFieldSource(
	const radTCoefficientFunctionFieldSource& src)
	: radTg3d(src), cf_callback(src.cf_callback)
{
	if(cf_callback) {
		Py_INCREF(cf_callback);
	}
}

//-------------------------------------------------------------------------

radTCoefficientFunctionFieldSource::~radTCoefficientFunctionFieldSource()
{
	if(cf_callback) {
		// Check if Python is still initialized before trying to acquire GIL
		// During interpreter shutdown, Py_IsInitialized() returns 0
		if(Py_IsInitialized()) {
			PyGILState_STATE gstate = PyGILState_Ensure();
			Py_DECREF(cf_callback);
			PyGILState_Release(gstate);
		}
		// If Python is shutting down, let it handle cleanup
		// Attempting to DECREF during shutdown can cause crashes
	}
}

//-------------------------------------------------------------------------

namespace {
struct CallbackGIL {
    PyGILState_STATE state = PyGILState_Ensure();
    ~CallbackGIL() { PyGILState_Release(state); }
};

struct ReleasePythonObject {
    void operator()(PyObject* object) const { Py_DECREF(object); }
};
using PythonObject = std::unique_ptr<PyObject, ReleasePythonObject>;

[[noreturn]] void ThrowCallbackError(const char* context)
{
    PyObject* type = nullptr;
    PyObject* value = nullptr;
    PyObject* traceback = nullptr;
    PyErr_Fetch(&type, &value, &traceback);
    PyErr_NormalizeException(&type, &value, &traceback);
    PythonObject ownedType(type), ownedValue(value), ownedTraceback(traceback);
    std::string message = context;
    PythonObject name(type ? PyObject_GetAttrString(type, "__name__") : nullptr);
    if(name) {
        message += ": ";
        if(const char* text = PyUnicode_AsUTF8AndSize(name.get(), nullptr)) message += text;
    }
    PythonObject description(value ? PyObject_Str(value) : nullptr);
    if(description) {
        if(const char* text = PyUnicode_AsUTF8AndSize(description.get(), nullptr)) {
            message += ": ";
            message += text;
        }
    }
    PyErr_Clear();
    throw radTBackgroundFieldError(message);
}

// PyFloat_AsDouble keeps only the real part of a NumPy complex scalar.
bool IsComplexNumber(PyObject* item)
{
    if(PyComplex_Check(item)) return true;
    if(PyFloat_Check(item) || PyLong_Check(item)) return false;
    PythonObject dtype(PyObject_GetAttrString(item, "dtype"));
    PythonObject kind(dtype ? PyObject_GetAttrString(dtype.get(), "kind") : nullptr);
    if(!kind) { PyErr_Clear(); return false; }
    return PyUnicode_Check(kind.get()) && PyUnicode_CompareWithASCIIString(kind.get(), "c") == 0;
}

TVector3d ReadCallbackVector(PyObject* object)
{
    if(!PySequence_Check(object) || PyUnicode_Check(object) || PyBytes_Check(object))
        throw radTBackgroundFieldError("BackgroundField must return a sequence of 3 real numbers");

    const bool list = PyList_CheckExact(object);
    const bool tuple = PyTuple_CheckExact(object);
    const Py_ssize_t size = list ? PyList_Size(object) :
                            tuple ? PyTuple_Size(object) : PySequence_Size(object);
    if(size < 0) ThrowCallbackError("BackgroundField sequence length failed");
    if(size != 3)
        throw radTBackgroundFieldError("BackgroundField must return exactly 3 components");

    double components[3];
    for(Py_ssize_t i = 0; i < 3; ++i) {
        PythonObject ownedItem;
        PyObject* item;
        if(list) item = PyList_GetItem(object, i);
        else if(tuple) item = PyTuple_GetItem(object, i);
        else {
            ownedItem.reset(PySequence_GetItem(object, i));
            item = ownedItem.get();

        }
        if(!item) ThrowCallbackError("BackgroundField component lookup failed");
        if(IsComplexNumber(item))
            throw radTBackgroundFieldError("BackgroundField components must be real numbers");
        components[i] = PyFloat_AsDouble(item);
        if(components[i] == -1.0 && PyErr_Occurred())
            ThrowCallbackError("BackgroundField components must be real numbers");
        // Inspect the exponent directly because the native build enables fast-math.
        constexpr std::uint64_t exponentMask = 0x7ff0000000000000ULL;
        if((std::bit_cast<std::uint64_t>(components[i]) & exponentMask) == exponentMask)
            throw radTBackgroundFieldError("BackgroundField components must be finite");
    }
    return TVector3d(components[0], components[1], components[2]);
}
}

void radTCoefficientFunctionFieldSource::B_comp(radTField* field)
{
    if(field->FieldKey.Phi_)
        throw radTBackgroundFieldError("BackgroundField does not provide magnetic scalar potential");

    CallbackGIL gil;
    PythonObject coords(PyList_New(3));
    if(!coords) ThrowCallbackError("BackgroundField coordinate allocation failed");
    const double position[] = {field->P.x, field->P.y, field->P.z};
    for(Py_ssize_t i = 0; i < 3; ++i) {
        PyObject* component = PyFloat_FromDouble(position[i]);
        if(!component) ThrowCallbackError("BackgroundField coordinate allocation failed");
        if(PyList_SetItem(coords.get(), i, component) < 0) ThrowCallbackError("BackgroundField coordinate assignment failed");
    }

    PythonObject result(PyObject_CallFunctionObjArgs(cf_callback, coords.get(), nullptr));
    if(!result) ThrowCallbackError("BackgroundField callback failed");

    PyObject* flux = result.get();
    PyObject* potential = nullptr;
    if(PyDict_Check(flux)) {
        flux = PyDict_GetItemString(result.get(), "B");
        potential = PyDict_GetItemString(result.get(), "A");
        if(!flux || PyDict_Size(result.get()) != (potential ? 2 : 1))
            throw radTBackgroundFieldError("BackgroundField dictionary requires key 'B' and allows only optional key 'A'");
    }
    if(field->FieldKey.A_ && !potential)
        throw radTBackgroundFieldError("BackgroundField vector potential requires key 'A'");

    const TVector3d b = ReadCallbackVector(flux) * 795774.715459;
    if(potential) {
        const TVector3d a = ReadCallbackVector(potential);
        if(field->FieldKey.A_) field->A += a;
    }
    if(field->FieldKey.B_) field->B += b;
    if(field->FieldKey.H_) field->H += b;
}

//-------------------------------------------------------------------------

// radTCoefficientFunctionFieldSource::Dump / DumpBin REMOVED (Phase B2b/B2c, 2026-04-15)

//-------------------------------------------------------------------------

int radTCoefficientFunctionFieldSource::DuplicateItself(
	radThg& hg, radTApplication*, char)
{
	return FinishDuplication(new radTCoefficientFunctionFieldSource(*this), hg);
}

int radTApplication::SetCoefficientFunctionFieldSource(PyObject* callback)
{
	if(!callback) return 0;
	if(!PyCallable_Check(callback)) {
		Send.ErrorMessage("Radia::Error: Callback must be callable");
		return 0;
	}

	try
	{
		radThg hg(new radTCoefficientFunctionFieldSource(callback));
		int ElemKey = AddElementToContainer(hg);
		if(SendingIsRequired) Send.Int(ElemKey);
		return ElemKey;
	}
	catch(...)
	{
		Initialize();
		return 0;
	}
}

extern radTApplication rad;
extern radTIOBuffer ioBuffer;

int CALL RadObjBckgCF(int* n, PyObject* callback)
{
	rad.SetCoefficientFunctionFieldSource(callback);

	*n = ioBuffer.OutInt();
	return ioBuffer.OutErrorStatus();
}
