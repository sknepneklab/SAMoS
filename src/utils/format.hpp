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
 * \file format.hpp
 * \brief Minimal, type-safe replacement for boost::format.
 *
 * Usage is identical to Boost:  out << format("%d %12.6e") % i % x;
 * Like Boost (and unlike printf) the conversion character only sets stream
 * flags, so passing a double to %d or an int to %f is safe.
 */

#ifndef __SAMOS_FORMAT_HPP__
#define __SAMOS_FORMAT_HPP__

#include <cctype>
#include <ios>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace samos
{

class format
{
public:
  explicit format(const std::string& fmt) { parse(fmt); }

  template <typename T>
  format& operator%(const T& value)
  {
    if (m_next >= m_specs.size())
      throw std::runtime_error("format: too many arguments for format string");
    Spec& s = m_specs[m_next++];
    std::ostringstream oss;
    oss.imbue(std::locale::classic());
    apply(s, oss);
    oss << value;
    std::string out = oss.str();
    if (s.conv == 'c' && !out.empty()) out = out.substr(0, 1);
    if (s.conv == 'X') for (auto& c : out) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    s.value = out;
    s.set = true;
    return *this;
  }

  std::string str() const
  {
    std::string r;
    for (const auto& s : m_specs)
    {
      r += s.literal;
      if (s.is_arg)
      {
        if (!s.set) throw std::runtime_error("format: too few arguments for format string");
        r += s.value;
      }
    }
    return r;
  }

  friend std::ostream& operator<<(std::ostream& os, const format& f) { return os << f.str(); }

private:
  struct Spec
  {
    std::string literal;   // text preceding this directive
    bool is_arg = false;
    bool left = false, zero = false, plus = false, space = false, alt = false;
    int width = -1, precision = -1;
    char conv = 's';
    bool set = false;
    std::string value;
  };

  std::vector<Spec> m_specs;
  std::size_t m_next = 0;

  void parse(const std::string& f)
  {
    Spec cur;
    std::size_t i = 0, n = f.size();
    while (i < n)
    {
      if (f[i] != '%') { cur.literal += f[i++]; continue; }
      if (i + 1 < n && f[i + 1] == '%') { cur.literal += '%'; i += 2; continue; }
      i++;
      cur.is_arg = true;
      for (; i < n; i++)
      {
        char c = f[i];
        if (c == '-') cur.left = true;
        else if (c == '0') cur.zero = true;
        else if (c == '+') cur.plus = true;
        else if (c == ' ') cur.space = true;
        else if (c == '#') cur.alt = true;
        else break;
      }
      if (i < n && std::isdigit(static_cast<unsigned char>(f[i])))
      {
        cur.width = 0;
        while (i < n && std::isdigit(static_cast<unsigned char>(f[i]))) cur.width = 10 * cur.width + (f[i++] - '0');
      }
      if (i < n && f[i] == '.')
      {
        i++;
        cur.precision = 0;
        while (i < n && std::isdigit(static_cast<unsigned char>(f[i]))) cur.precision = 10 * cur.precision + (f[i++] - '0');
      }
      while (i < n && (f[i] == 'l' || f[i] == 'h' || f[i] == 'L' || f[i] == 'q' || f[i] == 'j' || f[i] == 'z')) i++;
      if (i < n) cur.conv = f[i++];
      m_specs.push_back(cur);
      cur = Spec();
    }
    m_specs.push_back(cur);  // trailing literal
  }

  static void apply(const Spec& s, std::ostream& os)
  {
    switch (s.conv)
    {
      case 'f': case 'F': os.setf(std::ios::fixed, std::ios::floatfield); break;
      case 'e': os.setf(std::ios::scientific, std::ios::floatfield); break;
      case 'E': os.setf(std::ios::scientific, std::ios::floatfield); os.setf(std::ios::uppercase); break;
      case 'x': os.setf(std::ios::hex, std::ios::basefield); break;
      case 'X': os.setf(std::ios::hex, std::ios::basefield); break;
      case 'o': os.setf(std::ios::oct, std::ios::basefield); break;
      default: break;
    }
    if (s.precision >= 0 && s.conv != 's' && s.conv != 'c') os.precision(s.precision);
    else if (s.conv == 'f' || s.conv == 'F' || s.conv == 'e' || s.conv == 'E') os.precision(6);
    if (s.plus) os.setf(std::ios::showpos);
    if (s.alt) os.setf(std::ios::showbase | std::ios::showpoint);
    if (s.width > 0) os.width(s.width);
    if (s.left) os.setf(std::ios::left, std::ios::adjustfield);
    else if (s.zero) { os.fill('0'); os.setf(std::ios::internal, std::ios::adjustfield); }
    else os.setf(std::ios::right, std::ios::adjustfield);
  }
};

inline std::string str(const format& f) { return f.str(); }

} // namespace samos

using samos::format;
using samos::str;

#endif
