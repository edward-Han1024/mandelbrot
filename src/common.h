// common.h: the file with most of the imports
// Copyright (C) 2025  Edward Han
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
// along with this program.  If not, see <https://www.gnu.org/licenses/>.

// Note: the following headers are not mine. Somebody else made and copyrighted
// them
#pragma once
#ifndef COMMON_H
#define COMMON_H
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <mutex>
#include <random>
#include <thread>
#define uint uint64_t // ehh. I'll fix this later.
#define u_long uint

// For arch specific code.
#if defined(__aarch64__) || defined(__arm64__) || defined(_M_ARM64)
#define ARM64 1
#else
#define ARM64 0
#endif
#if defined(__x86_64__) || defined(__amd64__) || defined(_M_X64) ||            \
    defined(_M_AMD64)
#define X64 1
#else
#define X64 0
#endif
#endif
