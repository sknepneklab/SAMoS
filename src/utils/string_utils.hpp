/* ***************************************************************************
 *
 *  Copyright (C) 2013-2026 University of Dundee
 *  All rights reserved.
 *
 *  This file is part of SAMoS (Soft Active Matter on Surfaces) program.
 *
 *  SAMoS is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  SAMoS is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 * ****************************************************************************/

/*!
 * \file string_utils.hpp
 * \brief Small standard-library replacements for the Boost string helpers
 *        (lexical_cast, trim, to_lower, replace_all, split) used in SAMoS.
 */

#ifndef __STRING_UTILS_HPP__
#define __STRING_UTILS_HPP__

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace samos
{

//! Thrown when lexical_cast cannot convert its argument (mirrors boost::bad_lexical_cast)
class bad_lexical_cast : public std::bad_cast
{
public:
  bad_lexical_cast() = default;
  explicit bad_lexical_cast(const std::string& what) : m_what("bad lexical cast: " + what) { }
  const char* what() const noexcept override { return m_what.c_str(); }
private:
  std::string m_what = "bad lexical cast: source type value could not be interpreted as target";
};

namespace detail
{
  //! Shortest decimal representation of a floating point number that round trips
  inline std::string float_to_string(double v)
  {
    char buf[64];
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    if (v > -1e15 && v < 1e15 && v == static_cast<double>(static_cast<long long>(v)))
    {
      std::snprintf(buf, sizeof(buf), "%.0f", v);   // integral values: no exponent, no decimals
      return std::string(buf);
    }
    for (int prec = 1; prec <= 17; prec++)
    {
      std::snprintf(buf, sizeof(buf), "%.*g", prec, v);
      if (std::strtod(buf, nullptr) == v) break;
    }
    return std::string(buf);
  }

  inline double string_to_double(const std::string& s)
  {
    if (s.empty() || std::isspace(static_cast<unsigned char>(s[0])))
      throw bad_lexical_cast("'" + s + "' is not a number");
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(s.c_str(), &end);
    if (end != s.c_str() + s.size() || errno == ERANGE)
      throw bad_lexical_cast("'" + s + "' is not a number");
    return v;
  }

  inline long long string_to_integer(const std::string& s)
  {
    if (s.empty() || std::isspace(static_cast<unsigned char>(s[0])))
      throw bad_lexical_cast("'" + s + "' is not an integer");
    char* end = nullptr;
    errno = 0;
    long long v = std::strtoll(s.c_str(), &end, 10);
    if (end != s.c_str() + s.size() || errno == ERANGE)
      throw bad_lexical_cast("'" + s + "' is not an integer");
    return v;
  }
}

/*! Drop-in replacement for boost::lexical_cast for the conversions used in SAMoS:
 *  string -> number (strict, the whole string must be consumed), number -> string,
 *  and anything streamable -> string.
 */
template <typename Target, typename Source>
Target lexical_cast(const Source& src)
{
  if constexpr (std::is_same_v<Target, std::string>)
  {
    if constexpr (std::is_same_v<Source, std::string>)
      return src;
    else if constexpr (std::is_convertible_v<Source, const char*>)
      return std::string(src);
    else if constexpr (std::is_same_v<Source, bool>)
      return src ? "1" : "0";
    else if constexpr (std::is_floating_point_v<Source>)
      return detail::float_to_string(static_cast<double>(src));
    else if constexpr (std::is_integral_v<Source> && !std::is_same_v<Source, char>)
      return std::to_string(src);
    else
    {
      std::ostringstream oss;
      oss << src;
      return oss.str();
    }
  }
  else
  {
    std::string s;
    if constexpr (std::is_convertible_v<Source, std::string>)
      s = std::string(src);
    else
      s = lexical_cast<std::string>(src);
    if constexpr (std::is_same_v<Target, bool>)
    {
      if (s == "1") return true;
      if (s == "0") return false;
      throw bad_lexical_cast("'" + s + "' is not a boolean (0 or 1)");
    }
    else if constexpr (std::is_floating_point_v<Target>)
      return static_cast<Target>(detail::string_to_double(s));
    else if constexpr (std::is_integral_v<Target>)
    {
      long long v = detail::string_to_integer(s);
      if (v < static_cast<long long>(std::numeric_limits<Target>::min()) ||
          v > static_cast<long long>(std::numeric_limits<Target>::max()))
        throw bad_lexical_cast("'" + s + "' is out of range");
      return static_cast<Target>(v);
    }
    else
    {
      std::istringstream iss(s);
      Target t;
      if (!(iss >> t) || !iss.eof())
        throw bad_lexical_cast("'" + s + "'");
      return t;
    }
  }
}

//! Lower-case copy of a string
inline std::string to_lower_copy(const std::string& s)
{
  std::string r(s);
  std::transform(r.begin(), r.end(), r.begin(), [](unsigned char c) { return std::tolower(c); });
  return r;
}

//! Lower-case a string in place
inline void to_lower(std::string& s) { s = to_lower_copy(s); }

//! Remove leading and trailing white space in place
inline void trim(std::string& s)
{
  auto not_space = [](unsigned char c) { return !std::isspace(c); };
  s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_space));
  s.erase(std::find_if(s.rbegin(), s.rend(), not_space).base(), s.end());
}

//! Replace all occurrences of \p from with \p to in place
inline void replace_all(std::string& s, const std::string& from, const std::string& to)
{
  if (from.empty()) return;
  std::size_t pos = 0;
  while ((pos = s.find(from, pos)) != std::string::npos)
  {
    s.replace(pos, from.size(), to);
    pos += to.size();
  }
}

/*! Split a string at every occurrence of a separator. A separator is either a run of
 *  white space or a single comma (this reproduces the regex "\\s+|,|\\t" used before).
 */
inline std::vector<std::string> split_line(const std::string& str)
{
  std::vector<std::string> parts;
  std::string current;
  std::size_t i = 0;
  while (i < str.size())
  {
    unsigned char c = str[i];
    if (std::isspace(c))
    {
      parts.push_back(current);
      current.clear();
      while (i < str.size() && std::isspace(static_cast<unsigned char>(str[i]))) i++;
    }
    else if (c == ',')
    {
      parts.push_back(current);
      current.clear();
      i++;
    }
    else
    {
      current += str[i];
      i++;
    }
  }
  parts.push_back(current);
  return parts;
}

} // namespace samos

using samos::lexical_cast;
using samos::bad_lexical_cast;
using samos::to_lower_copy;
using samos::to_lower;
using samos::trim;
using samos::replace_all;

#endif
