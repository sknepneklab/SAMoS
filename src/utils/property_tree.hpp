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
 * \file property_tree.hpp
 * \brief A small subset of boost::property_tree (ptree plus JSON/XML/INFO writers)
 *        sufficient for SAMoS configuration and mesh output.
 */

#ifndef __SAMOS_PROPERTY_TREE_HPP__
#define __SAMOS_PROPERTY_TREE_HPP__

#include <fstream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "string_utils.hpp"

namespace samos
{
namespace pt
{

class ptree
{
public:
  typedef std::pair<std::string, ptree> value_type;

  //! Set the value at a dotted path, creating nodes as needed (replaces existing value)
  template <typename T>
  ptree& put(const std::string& path, const T& value)
  {
    ptree& node = walk(path, false);
    node.m_data = lexical_cast<std::string>(value);
    return node;
  }

  //! Add a new node at a dotted path (the last element is always appended)
  template <typename T>
  ptree& add(const std::string& path, const T& value)
  {
    ptree& node = walk(path, true);
    node.m_data = lexical_cast<std::string>(value);
    return node;
  }

  //! Add a child subtree at a dotted path (always appended)
  ptree& add_child(const std::string& path, const ptree& child)
  {
    ptree& node = walk(path, true);
    node = child;
    return node;
  }

  void push_back(const value_type& v) { m_children.push_back(v); }

  const std::string& data() const { return m_data; }
  const std::vector<value_type>& children() const { return m_children; }
  bool empty() const { return m_children.empty(); }

private:
  std::string m_data;
  std::vector<value_type> m_children;

  ptree& walk(const std::string& path, bool append_last)
  {
    ptree* node = this;
    if (path.empty()) return *node;
    std::size_t start = 0;
    while (true)
    {
      std::size_t dot = path.find('.', start);
      std::string key = path.substr(start, dot == std::string::npos ? std::string::npos : dot - start);
      bool last = (dot == std::string::npos);
      ptree* next = nullptr;
      if (!(last && append_last))
        for (auto& c : node->m_children)
          if (c.first == key) { next = &c.second; break; }
      if (!next)
      {
        node->m_children.emplace_back(key, ptree());
        next = &node->m_children.back().second;
      }
      node = next;
      if (last) break;
      start = dot + 1;
    }
    return *node;
  }
};

namespace detail
{
  inline std::string json_escape(const std::string& s)
  {
    std::string r;
    for (char c : s)
    {
      switch (c)
      {
        case '"': r += "\\\""; break;
        case '\\': r += "\\\\"; break;
        case '\n': r += "\\n"; break;
        case '\t': r += "\\t"; break;
        case '/': r += "\\/"; break;
        default: r += c;
      }
    }
    return r;
  }

  inline std::string xml_escape(const std::string& s)
  {
    std::string r;
    for (char c : s)
    {
      switch (c)
      {
        case '<': r += "&lt;"; break;
        case '>': r += "&gt;"; break;
        case '&': r += "&amp;"; break;
        case '"': r += "&quot;"; break;
        default: r += c;
      }
    }
    return r;
  }

  inline bool is_array(const ptree& t)
  {
    if (t.empty()) return false;
    for (const auto& c : t.children())
      if (!c.first.empty()) return false;
    return true;
  }

  inline void write_json_node(std::ostream& os, const ptree& t, int indent)
  {
    std::string pad(4 * indent, ' ');
    if (t.empty())
    {
      os << "\"" << json_escape(t.data()) << "\"";
      return;
    }
    bool arr = is_array(t);
    os << (arr ? "[" : "{") << "\n";
    const auto& ch = t.children();
    for (std::size_t i = 0; i < ch.size(); i++)
    {
      os << pad << "    ";
      if (!arr) os << "\"" << json_escape(ch[i].first) << "\": ";
      write_json_node(os, ch[i].second, indent + 1);
      if (i + 1 < ch.size()) os << ",";
      os << "\n";
    }
    os << pad << (arr ? "]" : "}");
  }

  inline void write_xml_node(std::ostream& os, const ptree& t)
  {
    os << xml_escape(t.data());
    for (const auto& c : t.children())
    {
      os << "<" << c.first << ">";
      write_xml_node(os, c.second);
      os << "</" << c.first << ">";
    }
  }

  inline std::string info_quote(const std::string& s)
  {
    if (s.empty()) return "\"\"";
    for (char c : s)
      if (c == ' ' || c == '\t' || c == '"' || c == ';' || c == '{' || c == '}')
        return "\"" + json_escape(s) + "\"";
    return s;
  }

  inline void write_info_node(std::ostream& os, const ptree& t, int indent)
  {
    std::string pad(4 * indent, ' ');
    for (const auto& c : t.children())
    {
      os << pad << info_quote(c.first);
      if (!c.second.data().empty()) os << " " << info_quote(c.second.data());
      os << "\n";
      if (!c.second.empty())
      {
        os << pad << "{\n";
        write_info_node(os, c.second, indent + 1);
        os << pad << "}\n";
      }
    }
  }

  inline std::ofstream open_or_throw(const std::string& name)
  {
    std::ofstream f(name);
    if (!f) throw std::runtime_error("Could not open " + name + " for writing.");
    return f;
  }
}

inline void write_json(std::ostream& os, const ptree& t)
{
  if (t.empty() && t.data().empty()) { os << "{\n}\n"; return; }
  detail::write_json_node(os, t, 0);
  os << "\n";
}

inline void write_json(const std::string& file, const ptree& t)
{
  std::ofstream f = detail::open_or_throw(file);
  write_json(f, t);
}

inline void write_xml(std::ostream& os, const ptree& t)
{
  os << "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n";
  detail::write_xml_node(os, t);
  os << "\n";
}

inline void write_xml(const std::string& file, const ptree& t)
{
  std::ofstream f = detail::open_or_throw(file);
  write_xml(f, t);
}

inline void write_info(std::ostream& os, const ptree& t) { detail::write_info_node(os, t, 0); }

inline void write_info(const std::string& file, const ptree& t)
{
  std::ofstream f = detail::open_or_throw(file);
  write_info(f, t);
}

} // namespace pt
} // namespace samos

#endif
