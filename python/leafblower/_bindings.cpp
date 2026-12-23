#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "leafblower.h"
#include "types.hpp"
#include <vector>
#include <string>
#include <cstring>
#include <type_traits>

namespace py = pybind11;

// The GIL is released during rk_calibrate(); both callbacks take it back. A KeyboardInterrupt or SystemExit stays set as
// the Python error of this thread, and calibrate() raises it.
static void py_log_trampoline(const char* msg, void* ctx) {
    py::gil_scoped_acquire gil;
    // Handlers of pending signals run here, not inside the log function, where their exception would count as a log failure.
    if (PyErr_Occurred() || PyErr_CheckSignals() != 0) return;
    PyObject* str = PyUnicode_FromString(msg);
    PyObject* res = str ? PyObject_CallOneArg(static_cast<PyObject*>(ctx), str) : nullptr;
    if (!res && PyErr_ExceptionMatches(PyExc_Exception)) PyErr_Clear();  // log failure must not abort calibration
    Py_XDECREF(res);
    Py_XDECREF(str);
}
static int py_poll(void*) {
    py::gil_scoped_acquire gil;
    return PyErr_Occurred() || PyErr_CheckSignals() != 0;
}

PYBIND11_MODULE(_leafblower, m) {
#if LBW_HAS_GLIBC_MVEC
    // The solver sources are built with AVX2. Stop here, before a call reaches them.
    if (!__builtin_cpu_supports("avx2"))
        throw py::import_error("leafblower: this wheel needs a CPU with AVX2. Build from source: "
                               "pip install --no-binary leafblower leafblower");
#endif
    m.doc() = "leafblower C API bindings";

    m.def("calibrate",
        [](int n, int K,
           py::array_t<double, py::array::c_style | py::array::forcecast> weights_np,
           std::vector<py::array_t<int32_t, py::array::c_style | py::array::forcecast>> group_ids_list,
           std::vector<int> cat_counts_list,
           std::vector<py::array_t<double, py::array::c_style | py::array::forcecast>> targets_list,
           py::dict params_dict,
           py::object log_callable)
        -> py::tuple {
            // CR-E12 (5ye4.12): the former float64 dtype guard here was dead code —
            // py::array::forcecast on weights_np has already coerced any numeric input
            // to float64 by this point, so kind!='f'/itemsize!=8 was unreachable.
            // NOTE: group_ids_list uses forcecast to int32, so an int64 group_ids array
            // is value-truncated to int32. group_ids MUST be category codes in
            // [0, cat_counts[k]) or -1 (=NA) — always well within int32. A direct
            // calibrate() caller passing raw IDs above 2^31 will have them truncated:
            // wraps landing outside [-1, cat_counts[k]) are REJECTED as RK_ERR_BADARG by
            // the C solver's range check (validation.cpp), but wraps landing in-range
            // (incl. 2^32-1 -> -1 = silent NA) silently corrupt group assignment. Pass codes.
            if (weights_np.ndim() != 1 || weights_np.size() != n)
                throw py::value_error("weights must be 1D array of length n");

            // Copy weights (so we can return a new array without aliasing)
            std::vector<double> weights_copy(weights_np.data(), weights_np.data() + n);

            // CR-E2 (5ye4.2): validate per-margin container sizes vs K BEFORE any
            // pointer is taken. std::vector::operator[] is UB out of bounds, and
            // the C solver reads cat_counts[k] elements from targets[k]; a raw
            // calibrate() call with a short list otherwise segfaults / reads garbage.
            if ((int)group_ids_list.size() != K)
                throw py::value_error("group_ids_list must have length K=" +
                    std::to_string(K) + " (got " + std::to_string(group_ids_list.size()) + ")");
            if ((int)cat_counts_list.size() != K)
                throw py::value_error("cat_counts_list must have length K=" +
                    std::to_string(K) + " (got " + std::to_string(cat_counts_list.size()) + ")");
            if ((int)targets_list.size() != K)
                throw py::value_error("targets_list must have length K=" +
                    std::to_string(K) + " (got " + std::to_string(targets_list.size()) + ")");

            // Build group_ids pointers
            std::vector<const int32_t*> gid_ptrs(K);
            // group_ids_list elements outlive rk_calibrate() — raw pointer capture is safe.
            // forcecast may allocate a temporary; that temporary lives in group_ids_list[k].
            for (int k = 0; k < K; k++) {
                auto& arr = group_ids_list[k];
                if (arr.size() != (size_t)n)
                    throw py::value_error("group_ids[k] length must equal n");
                gid_ptrs[k] = arr.data();
            }

            // Build targets pointers
            std::vector<const double*> tgt_ptrs(K);
            for (int k = 0; k < K; k++) {
                // CR-E2: the C solver reads cat_counts[k] doubles from tgt_ptrs[k];
                // a shorter targets array reads out of bounds.
                if ((int)targets_list[k].size() != cat_counts_list[k])
                    throw py::value_error("targets_list[" + std::to_string(k) +
                        "] length " + std::to_string(targets_list[k].size()) +
                        " but cat_counts_list[" + std::to_string(k) + "] expects " +
                        std::to_string(cat_counts_list[k]));
                tgt_ptrs[k] = targets_list[k].data();
            }

            // Build params
            rk_params_t p;
            rk_params_init(&p);
            const auto read = [&](const char* name, auto& field) {
                using T = std::decay_t<decltype(field)>;
                if (!params_dict.contains(name)) return;
                try {
                    field = static_cast<T>(params_dict[name].cast<std::conditional_t<std::is_same_v<T, double>, double, int>>());
                } catch (const py::cast_error&) {
                    throw py::value_error(std::string("leafblower: ") + name + " has a wrong type or is out of range");
                }
            };
            read("min_weight", p.min_weight);
            read("max_weight", p.max_weight);
            read("inner_max_iter", p.inner_max_iter);
            read("tol_abs", p.tol_abs);
            read("verbose", p.verbose);
            read("algorithm", p.algorithm);
            read("bounds_mode", p.bounds_mode);
            read("pct_tol", p.pct_tol);
            read("absolute_tol", p.absolute_tol);
            read("metric", p.metric);
            read("rule", p.rule);
            read("stop_when", p.stop_when);
            read("scheduler", p.scheduler);
            read("accelerate", p.accelerate);
            read("ridge_lambda", p.ridge_lambda);

            // Wire log callback if verbose and callable provided
            if (!log_callable.is_none() && p.verbose > 0) {
                p.log_fn  = py_log_trampoline;
                p.log_ctx = log_callable.ptr();
            }
            p.poll_fn = py_poll;

            rk_result_t result;
            rk_result_init(&result);  // sets sentinel +Inf on best_error,
                                      // convergence_tol=0.001 etc. Bare memset()
                                      // here would zero those — Python callers
                                      // saw best_error=0.0 on solver failure.
            py::list rows;  // per margin the number of rows of each category
            std::vector<int*> row_ptrs;
            for (int count : cat_counts_list) {
                py::array_t<int> r(count);
                row_ptrs.push_back(r.mutable_data());
                rows.append(r);
            }
            lbw::DispatchResult dres;
            int rc;
            {
                py::gil_scoped_release release;
                rc = lbw::calibrate(n, K, weights_copy.data(), gid_ptrs.data(), cat_counts_list.data(),
                                    tgt_ptrs.data(), &p, &result, dres, row_ptrs.data());
            }
            if (PyErr_Occurred()) throw py::error_already_set();

            // Return (status, weights_out_copy, result_dict)
            // weights_out is a NEW ndarray — never a view into input
            py::array_t<double> weights_out(n);
            std::memcpy(weights_out.mutable_data(), weights_copy.data(), (size_t)n * sizeof(double));

            py::dict result_dict;
            result_dict["status"]           = result.status;
            result_dict["iterations"]       = result.iterations;
            result_dict["max_error"]        = result.max_error;
            result_dict["algorithm_used"]   = (int)result.algorithm_used;
            result_dict["message"]          = std::string(result.message);
            result_dict["n_bounds_violated"] = result.n_bounds_violated;
            result_dict["n_bounds_clamped"]  = result.n_bounds_clamped;
            // Extended result fields (WU-G)
            result_dict["mean_error"]          = result.mean_error;
            result_dict["kl"]                  = result.kl;
            result_dict["margin_kl"]           = result.margin_kl;
            result_dict["weight_kl"]           = result.weight_kl;
            result_dict["design_effect"]       = result.design_effect;
            result_dict["effective_observations"] = result.effective_observations;
            result_dict["chi2"]                = result.chi2;
            result_dict["l1_weight_change"]    = result.l1_weight_change;
            result_dict["grake_norm"]          = result.grake_norm;
            result_dict["convergence_metric"]  = result.convergence_metric;
            result_dict["convergence_rule"]    = result.convergence_rule;
            result_dict["convergence_tol"]     = result.convergence_tol;
            result_dict["convergence_iter"]               = result.convergence_iter;
            result_dict["convergence_solver_objective"]   = result.convergence_solver_objective;
            result_dict["best_error"]          = result.best_error;
            result_dict["best_iter"]           = result.best_iter;
            result_dict["lm_mu_final"]         = dres.lm_mu_final;
            result_dict["category_rows"]       = rows;

            return py::make_tuple(rc, weights_out, result_dict);
        },
        py::arg("n"), py::arg("K"), py::arg("weights"),
        py::arg("group_ids"), py::arg("cat_counts"), py::arg("targets"),
        py::arg("params") = py::dict(),
        py::arg("log_callable") = py::none(),
        "Calibrate survey weights in-place. Returns (status, weights_copy, result_dict)."
    );

    m.def("_distinct_objects",
        [](py::array objects) -> py::object {
            if (objects.ndim() != 1 || objects.dtype().kind() != 'O')
                throw py::value_error("objects must be a 1-D array of dtype object");
            const int n = static_cast<int>(objects.shape(0));
            py::array_t<int> codes(n);
            int* code = codes.mutable_data();
            const int size = lbw::number_distinct(objects.data(), sizeof(PyObject*), objects.strides(0), n, 0, n / 4, code);
            if (size < 0) throw std::bad_alloc();
            if (size > n / 4) return py::none();
            py::array_t<int> first(size);
            int* row = first.mutable_data();
            for (int i = 0, k = 0; k < size; ++i) if (code[i] == k) row[k++] = i;
            return py::make_tuple(codes, first);
        },
        py::arg("objects"),
        "(codes, first): objects[first][codes] is objects. None when more than a quarter of the rows have their own object."
    );

    m.def("_design_effect",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> weights,
           py::object outcome_obj,
           std::vector<py::array_t<int32_t, py::array::c_style | py::array::forcecast>> group_ids_list,
           std::vector<int> cat_counts) -> py::dict {
            py::buffer_info w_info = weights.request();
            // CR-E11 (5ye4.11): forcecast casts dtype but does NOT promote rank,
            // so a 0-d input (e.g. np.asarray(np.float64(1.0)) or a bare float)
            // reaches here with ndim==0 and shape[0] is then an OOB read (UB).
            // The public design_effect() wrapper pre-promotes via ascontiguousarray
            // (ndim>=1), but the raw binding is directly callable — guard it here.
            if (w_info.ndim != 1)
                throw py::value_error("w must be a 1-D array, got ndim=" +
                                      std::to_string(w_info.ndim));
            const int n = static_cast<int>(w_info.shape[0]);
            const double* w_ptr = static_cast<const double*>(w_info.ptr);

            const double* y_ptr = nullptr;
            py::array_t<double, py::array::c_style | py::array::forcecast> y_arr;
            if (!outcome_obj.is_none()) {
                y_arr = outcome_obj.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>();
                if (y_arr.size() != n) throw py::value_error("design_effect: outcome must have the length of weights");
                y_ptr = y_arr.data();
            }

            const int K = static_cast<int>(group_ids_list.size());
            if (cat_counts.size() != group_ids_list.size())
                throw py::value_error("design_effect: group_ids and cat_counts must have the same length");
            std::vector<const int32_t*> ids;
            for (const auto& g : group_ids_list) {
                if (g.size() != n) throw py::value_error("design_effect: each group_ids entry must have length n");
                ids.push_back(g.data());
            }

            rk_design_effect_result_t out;
            const int status = rk_design_effect(w_ptr, y_ptr, ids.data(), cat_counts.data(), n, K, &out);
            if (status == RK_ERR_BADARG)
                throw py::value_error(std::string("design_effect: ") + out.message);
            if (status != RK_OK)
                throw std::runtime_error(std::string("design_effect: ") + out.message);

            py::dict result;
            result["deff_K"]   = out.deff_K;
            result["deff_H"]   = out.deff_H;
            result["message"]  = std::string(out.message);
            return result;
        },
        py::arg("weights"),
        py::arg("outcome") = py::none(),
        py::arg("group_ids") = py::list(),
        py::arg("cat_counts") = py::list(),
        "Compute Kish (1965) deff_K and H&V (2015) Eq 3.5 deff_H.\n"
        "Returns dict with keys: deff_K, deff_H, message.\n"
        "Henry, K.A. & Valliant, R. (2015) Survey Methodology 41(2), 315-331."
    );
}
