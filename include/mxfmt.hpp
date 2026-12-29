/** \file mxfmt.hpp
 * \brief Selects the text formatting library, and provides it in the mx::fmt namespace.
 *
 * libstdc++ first shipped the C++20 `<format>` header with GCC 13. Older versions require libfmt
 * (https://fmt.dev), which is used header-only so that nothing additional needs to be linked.
 *
 * Include this file instead of `<format>` or `<fmt/format.h>`. Within namespace mx call the functions as
 * `fmt::format`, etc. Elsewhere call them as `mx::fmt::format`, etc.
 *
 * Nothing is added to the global namespace fmt, so code which uses mxlib can also use libfmt directly.
 *
 * \note With libstdc++ older than 13, include this file before any libfmt header. Otherwise libfmt is not
 * header-only in that translation unit, and it must be linked with `-lfmt`.
 *
 * \ingroup error_handling_files
 */

//***********************************************************************//
// Copyright 2026 Jared R. Males (jaredmales@gmail.com)
//
// This file is part of mxlib.
//
// mxlib is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// mxlib is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with mxlib.  If not, see <http://www.gnu.org/licenses/>.
//***********************************************************************//

#ifndef mxfmt_hpp
#define mxfmt_hpp

// Including any standard header defines _GLIBCXX_RELEASE when the standard library is libstdc++.
#include <version>

// This tests the version of libstdc++ rather than of the compiler, because clang normally uses the libstdc++ of an
// installed GCC. For GCC itself the two versions are the same. Other standard libraries use <format>.
// CMakeLists.txt checks for libfmt only when compiling with GCC.
#if defined( _GLIBCXX_RELEASE ) && _GLIBCXX_RELEASE < 13

#ifndef FMT_HEADER_ONLY
#define FMT_HEADER_ONLY
#endif

#include <fmt/format.h>

namespace mx
{

/// The text formatting functions, from either libfmt or the standard library.
namespace fmt
{

using ::fmt::format;
using ::fmt::format_error;
using ::fmt::format_to;
using ::fmt::format_to_n;
using ::fmt::formatted_size;
using ::fmt::make_format_args;
using ::fmt::vformat;
using ::fmt::vformat_to;

} // namespace fmt

} // namespace mx

#else

#include <format>

namespace mx
{

/// The text formatting functions, from either libfmt or the standard library.
namespace fmt
{

using std::format;
using std::format_error;
using std::format_to;
using std::format_to_n;
using std::formatted_size;
using std::make_format_args;
using std::vformat;
using std::vformat_to;

} // namespace fmt

} // namespace mx

#endif

#endif // mxfmt_hpp
