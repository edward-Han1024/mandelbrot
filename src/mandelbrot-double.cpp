// mandelbrot-double.cpp: mandelbrot for double precision
// Copyright (C) 2025-26  Edward Han
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>

#include "common.h"
#include "util.h"
#include <png++/png.hpp>

namespace {

inline png::rgb_pixel color_from_iters(double iters, uint64_t max_iterations,
                                       double max_iters_d,
                                       double colorlength_d) {
    if (iters == max_iters_d ||
        static_cast<uint64_t>(iters) >= max_iterations) {
        return png::rgb_pixel(0, 0, 0);
    }
    double tp = std::fmod(iters / colorlength_d, 1.0);
    if (tp < 0.0) {
        tp += 1.0;
    }
    return grad_0(tp);
}

inline double smooth_iters(uint64_t t, double mag2, double log_bailout) {
    double smooth =
        static_cast<double>(t) - std::log2(std::log(mag2) / log_bailout);
    return smooth > 0.0 ? smooth : 0.0;
}

#ifdef BURNINGSHIP
inline double burningship_iters_scalar(
#else
inline double mandelbrot_iters_scalar(
#endif
    double re, double im, uint64_t max_iters, double bailout,
    double log_bailout) {
    uint64_t t = 0;
    double wre = 0.0, wim = 0.0, wre2 = 0.0, wim2 = 0.0;
    const double im2 = im * im;

#ifndef BURNINGSHIP
    const double temp = re - 0.25;
    const double q = std::fma(temp, temp, im2);
    const double temp2 = q * (q + temp);
    if (temp2 * 4.0 <= im2) {
        return static_cast<double>(max_iters);
    }
    const double bulb_temp = temp + 1.25;
    if (std::fma(bulb_temp, bulb_temp, im2) <= 0.0625) {
        return static_cast<double>(max_iters);
    }
#endif

#ifdef TESTMASK
    return 1;
#endif

    while (t < max_iters) {
        wre2 = wre * wre;
        wim2 = wim * wim;
        if (wre2 + wim2 >= bailout) {
            break;
        }
#ifdef BURNINGSHIP
        const double awre = std::abs(wre);
        const double awim = std::abs(wim);
        wim = std::fma(awre + awre, awim, im);
#else
        wim = std::fma(wre + wre, wim, im);
#endif
        wre = wre2 - wim2 + re;
        ++t;
    }

    return (t == max_iters) ? static_cast<double>(t)
                            : smooth_iters(t, wre2 + wim2, log_bailout);
}

#if ARM64
#include <arm_neon.h>

inline bool any_lane_set(uint64x2_t mask) {
    return (vgetq_lane_u64(mask, 0) | vgetq_lane_u64(mask, 1)) != 0;
}

#ifdef BURNINGSHIP
inline void burningship_iters_neon(
#else
inline void mandelbrot_iters_neon(
#endif
    float64x2_t vre, float64x2_t vim, uint64_t max_iters, double bailout,
    double log_bailout, double out_iters[2]) {
    const float64x2_t vzero = vdupq_n_f64(0.0);
    const float64x2_t vbailout = vdupq_n_f64(bailout);
    const float64x2_t vim2 = vmulq_f64(vim, vim);
    const uint64x2_t vmax_iters_u64 = vdupq_n_u64(max_iters);
    const uint64x2_t vone_u64 = vdupq_n_u64(1);

    uint64x2_t active = vdupq_n_u64(~0ULL);
    uint64x2_t vt = vdupq_n_u64(0);
    float64x2_t vwre = vzero;
    float64x2_t vwim = vzero;
    float64x2_t vwre2 = vzero;
    float64x2_t vwim2 = vzero;

#ifndef BURNINGSHIP
    const float64x2_t vquarter = vdupq_n_f64(0.25);
    const float64x2_t vfour = vdupq_n_f64(4.0);
    const float64x2_t vbulb_shift = vdupq_n_f64(1.25);
    const float64x2_t vbulb_rad2 = vdupq_n_f64(0.0625);

    // Cardioid check
    const float64x2_t vtemp = vsubq_f64(vre, vquarter);
    const float64x2_t vq = vfmaq_f64(vim2, vtemp, vtemp);
    const float64x2_t vtemp2 = vmulq_f64(vq, vaddq_f64(vq, vtemp));
    const uint64x2_t in_cardioid = vcleq_f64(vmulq_f64(vtemp2, vfour), vim2);

    // Period-2 bulb check
    const float64x2_t vbulb_temp = vaddq_f64(vtemp, vbulb_shift);
    const uint64x2_t in_bulb =
        vcleq_f64(vfmaq_f64(vim2, vbulb_temp, vbulb_temp), vbulb_rad2);

    const uint64x2_t inside = vorrq_u64(in_cardioid, in_bulb);

    vt = vbslq_u64(inside, vmax_iters_u64, vt);
    active = vbicq_u64(active, inside);

    if (!any_lane_set(active)) {
        const double max_iters_d = static_cast<double>(max_iters);
        out_iters[0] = max_iters_d;
        out_iters[1] = max_iters_d;
        return;
    }
#endif

#ifdef TESTMASK
    const uint64x2_t test_res = vbslq_u64(active, vdupq_n_u64(1), vt);
    out_iters[0] = static_cast<double>(vgetq_lane_u64(test_res, 0));
    out_iters[1] = static_cast<double>(vgetq_lane_u64(test_res, 1));
    return;
#endif

    for (uint64_t step = 0; step < max_iters; ++step) {
        const float64x2_t next_wre2 = vmulq_f64(vwre, vwre);
        const float64x2_t next_wim2 = vmulq_f64(vwim, vwim);

        vwre2 = vbslq_f64(active, next_wre2, vwre2);
        vwim2 = vbslq_f64(active, next_wim2, vwim2);

        const float64x2_t vmag2 = vaddq_f64(vwre2, vwim2);
        const uint64x2_t escaped = vcgeq_f64(vmag2, vbailout);
        active = vbicq_u64(active, escaped);

        if (!any_lane_set(active)) {
            break;
        }

#ifdef BURNINGSHIP
        const float64x2_t vawre = vabsq_f64(vwre);
        const float64x2_t vawim = vabsq_f64(vwim);
        const float64x2_t two_re = vaddq_f64(vawre, vawre);
        const float64x2_t next_wim = vfmaq_f64(vim, two_re, vawim);
#else
        const float64x2_t two_re = vaddq_f64(vwre, vwre);
        const float64x2_t next_wim = vfmaq_f64(vim, two_re, vwim);
#endif
        const float64x2_t next_wre = vaddq_f64(vsubq_f64(vwre2, vwim2), vre);

        vwim = vbslq_f64(active, next_wim, vwim);
        vwre = vbslq_f64(active, next_wre, vwre);

        vt = vaddq_u64(vt, vandq_u64(active, vone_u64));
    }

    const uint64_t t0 = vgetq_lane_u64(vt, 0);
    const uint64_t t1 = vgetq_lane_u64(vt, 1);
    const double mag0 = vgetq_lane_f64(vwre2, 0) + vgetq_lane_f64(vwim2, 0);
    const double mag1 = vgetq_lane_f64(vwre2, 1) + vgetq_lane_f64(vwim2, 1);

    out_iters[0] = (t0 == max_iters) ? static_cast<double>(t0)
                                     : smooth_iters(t0, mag0, log_bailout);
    out_iters[1] = (t1 == max_iters) ? static_cast<double>(t1)
                                     : smooth_iters(t1, mag1, log_bailout);
}

#ifdef BURNINGSHIP
void burningship_work_double(
#else
void mandelbrot_work_double(
#endif
    std::atomic<uint64_t> &next_y, uint64_t height, uint64_t width,
    uint64_t max_iterations, uint64_t colorlength, double minre, double minim,
    png::image<png::rgb_pixel> &image, double bailout, double log_bailout,
    double temp3, double temp4) {
    const float64x2_t vminre = vdupq_n_f64(minre);
    const float64x2_t vtemp3 = vdupq_n_f64(temp3);
    const float64x2_t vstep4 = vdupq_n_f64(4.0 * temp3);
    const float64x2_t vstep2 = vdupq_n_f64(2.0 * temp3);

    const double x_init_lo[2] = {0.0, 1.0};
    const double x_init_hi[2] = {2.0, 3.0};
    const float64x2_t vx_lo = vld1q_f64(x_init_lo);
    const float64x2_t vx_hi = vld1q_f64(x_init_hi);

    const double max_iters_d = static_cast<double>(max_iterations);
    const double colorlength_d = static_cast<double>(colorlength);

    for (uint64_t y_ = next_y.fetch_add(1, std::memory_order_relaxed);
         y_ < height; y_ = next_y.fetch_add(1, std::memory_order_relaxed)) {
        const double im = std::fma(temp4, static_cast<double>(y_), minim);
        const float64x2_t vim = vdupq_n_f64(im);
        auto &row = image[height - y_ - 1];

        float64x2_t vre_lo = vfmaq_f64(vminre, vtemp3, vx_lo);
        float64x2_t vre_hi = vfmaq_f64(vminre, vtemp3, vx_hi);

        uint64_t x_ = 0;
        // Unrolled loop: process 4 pixels per iteration (2x float64x2_t)
        for (; x_ + 3 < width; x_ += 4) {
            double iters_lo[2];
            double iters_hi[2];
#ifdef BURNINGSHIP
            burningship_iters_neon(vre_lo, vim, max_iterations, bailout,
                                   log_bailout, iters_lo);
            burningship_iters_neon(vre_hi, vim, max_iterations, bailout,
                                   log_bailout, iters_hi);
#else
            mandelbrot_iters_neon(vre_lo, vim, max_iterations, bailout,
                                  log_bailout, iters_lo);
            mandelbrot_iters_neon(vre_hi, vim, max_iterations, bailout,
                                  log_bailout, iters_hi);
#endif
            row[x_ + 0] = color_from_iters(iters_lo[0], max_iterations,
                                           max_iters_d, colorlength_d);
            row[x_ + 1] = color_from_iters(iters_lo[1], max_iterations,
                                           max_iters_d, colorlength_d);
            row[x_ + 2] = color_from_iters(iters_hi[0], max_iterations,
                                           max_iters_d, colorlength_d);
            row[x_ + 3] = color_from_iters(iters_hi[1], max_iterations,
                                           max_iters_d, colorlength_d);

            vre_lo = vaddq_f64(vre_lo, vstep4);
            vre_hi = vaddq_f64(vre_hi, vstep4);
        }

        // 2-pixel NEON remainder
        float64x2_t vre_rem = vre_lo;
        if (x_ + 1 < width) {
            double iters_rem[2];
#ifdef BURNINGSHIP
            burningship_iters_neon(vre_rem, vim, max_iterations, bailout,
                                   log_bailout, iters_rem);
#else
            mandelbrot_iters_neon(vre_rem, vim, max_iterations, bailout,
                                  log_bailout, iters_rem);
#endif
            row[x_ + 0] = color_from_iters(iters_rem[0], max_iterations,
                                           max_iters_d, colorlength_d);
            row[x_ + 1] = color_from_iters(iters_rem[1], max_iterations,
                                           max_iters_d, colorlength_d);
            x_ += 2;
            vre_rem = vaddq_f64(vre_rem, vstep2);
        }

        // 1-pixel scalar tail if width is odd
        if (x_ < width) {
            const double re = std::fma(temp3, static_cast<double>(x_), minre);
#ifdef BURNINGSHIP
            const double iters = burningship_iters_scalar(
                re, im, max_iterations, bailout, log_bailout);
#else
            const double iters = mandelbrot_iters_scalar(re, im, max_iterations,
                                                         bailout, log_bailout);
#endif
            row[x_] = color_from_iters(iters, max_iterations, max_iters_d,
                                       colorlength_d);
        }
    }
}

#else // !ARM64

#ifdef BURNINGSHIP
void burningship_work_double(
#else
void mandelbrot_work_double(
#endif
    std::atomic<uint64_t> &next_y, uint64_t height, uint64_t width,
    uint64_t max_iterations, uint64_t colorlength, double minre, double minim,
    png::image<png::rgb_pixel> &image, double bailout, double log_bailout,
    double temp3, double temp4) {
    const double max_iters_d = static_cast<double>(max_iterations);
    const double colorlength_d = static_cast<double>(colorlength);

    for (uint64_t y_ = next_y.fetch_add(1, std::memory_order_relaxed);
         y_ < height; y_ = next_y.fetch_add(1, std::memory_order_relaxed)) {
        const double im = std::fma(temp4, static_cast<double>(y_), minim);
        auto &row = image[height - y_ - 1];

        for (uint64_t x_ = 0; x_ < width; ++x_) {
            const double re = std::fma(temp3, static_cast<double>(x_), minre);
#ifdef BURNINGSHIP
            const double iters = burningship_iters_scalar(
                re, im, max_iterations, bailout, log_bailout);
#else
            const double iters = mandelbrot_iters_scalar(re, im, max_iterations,
                                                         bailout, log_bailout);
#endif
            row[x_] = color_from_iters(iters, max_iterations, max_iters_d,
                                       colorlength_d);
        }
    }
}
#endif // ARM64

} // namespace

#ifdef BURNINGSHIP
int burningship(
#else
int mandelbrot(
#endif
    uint64_t height, uint64_t width, double centerre, double centerim,
    double bailout, double scale, uint64_t max_iterations, uint64_t colorlength,
    std::string filename) {
    if (height == 0 || width == 0) {
        std::cerr << "Error: Image dimensions must be greater than 0."
                  << std::endl;
        return 1;
    }
    if (colorlength == 0) {
        std::cerr << "Error: colorlength must be greater than 0." << std::endl;
        return 1;
    }
    if (max_iterations == 0) {
        // Use TESTMASK for testing the cardioid and lobe 1 mask
        std::cerr << "Error: max_iterations must be greater than 0."
                  << std::endl;
        return 1;
    }
    if (width > UINT32_MAX || height > UINT32_MAX ||
        width > UINT64_MAX / height) {
        // Large images will take forever, and png++ has a cap.
        std::cerr << "Error: Image dimensions exceed supported limits."
                  << std::endl;
        return 1;
    }
    if (!std::isfinite(centerre) || !std::isfinite(centerim) ||
        !std::isfinite(scale) || !std::isfinite(bailout)) {
        std::cerr << "Error: Floating-point parameters must be finite."
                  << std::endl;
        return 1;
    }
    if (scale <= 0.0) {
        std::cerr << "Error: scale must be greater than 0." << std::endl;
        return 1;
    }
    if (bailout < 4.0) {
        // Smooth coloring log bounds limits it, but the fractal has size 2.
        std::cerr << "Error: bailout must be at least 4.0 (escape radius 2.0)."
                  << std::endl;
        return 1;
    }
    if (filename.empty()) {
        std::cerr << "Error: Output filename cannot be empty." << std::endl;
        return 1;
    }

    const double aspect =
        static_cast<double>(width) / static_cast<double>(height);
    double lotemp = aspect / scale;
    const double minre = centerre - lotemp;
    const double dre = lotemp + lotemp;

    lotemp = 1.0 / scale;
    const double minim = centerim - lotemp;
    const double dim = lotemp + lotemp;

    const double temp3 = dre / static_cast<double>(width);
    const double temp4 = dim / static_cast<double>(height);
    const double log_bailout = std::log(bailout);

    png::image<png::rgb_pixel> image(width, height);
    const uint64_t num_threads =
        std::max<uint64_t>(1, std::thread::hardware_concurrency());

    std::vector<std::thread> threads;
    threads.reserve(num_threads);
    std::atomic<uint64_t> work_idx{0};

    for (uint64_t i = 0; i < num_threads; ++i) {
        threads.emplace_back(
#ifdef BURNINGSHIP
            burningship_work_double,
#else
            mandelbrot_work_double,
#endif
            std::ref(work_idx), height, width, max_iterations, colorlength,
            minre, minim, std::ref(image), bailout, log_bailout, temp3, temp4);
    }

    for (auto &t : threads) {
        t.join();
    }

    try {
        image.write(filename);
    } catch (const png::error &e) {
        std::cerr << "Error writing PNG: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
