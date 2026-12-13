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
 * \file filter_stream.hpp
 * \brief Output stream that optionally gzip-compresses data on its way to a file.
 *
 * Replaces the subset of boost::iostreams::filtering_ostream used by Dump:
 *   out.push(gzip_compressor(9));   // optional, once
 *   out.push(file);                 // attach an open std::ofstream
 *   out << ...;
 *   out.pop();                      // finish the gzip member and detach the file
 */

#ifndef __SAMOS_FILTER_STREAM_HPP__
#define __SAMOS_FILTER_STREAM_HPP__

#include <ostream>
#include <stdexcept>
#include <streambuf>
#include <vector>

#include <zlib.h>

namespace samos
{

//! Tag requesting gzip compression with the given level
struct gzip_compressor
{
  explicit gzip_compressor(int level = Z_DEFAULT_COMPRESSION) : level(level) { }
  int level;
};

class filter_streambuf : public std::streambuf
{
public:
  filter_streambuf() : m_buffer(1 << 16) { setp(m_buffer.data(), m_buffer.data() + m_buffer.size()); }
  ~filter_streambuf() override { detach(); }

  void set_compression(int level) { m_compress = true; m_level = level; }

  void attach(std::ostream& sink)
  {
    detach();
    m_sink = &sink;
    if (m_compress)
    {
      m_zs = z_stream();
      // windowBits 15 + 16 selects a gzip (not zlib) wrapper
      if (deflateInit2(&m_zs, m_level, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) != Z_OK)
        throw std::runtime_error("Could not initialise gzip compression.");
      m_z_active = true;
    }
  }

  void detach()
  {
    if (!m_sink) return;
    flush_buffer(true);
    if (m_z_active)
    {
      deflateEnd(&m_zs);
      m_z_active = false;
    }
    m_sink->flush();
    m_sink = nullptr;
  }

  bool attached() const { return m_sink != nullptr; }

protected:
  int_type overflow(int_type ch) override
  {
    if (!m_sink) return traits_type::eof();
    flush_buffer(false);
    if (!traits_type::eq_int_type(ch, traits_type::eof()))
    {
      *pptr() = traits_type::to_char_type(ch);
      pbump(1);
    }
    return traits_type::not_eof(ch);
  }

  int sync() override
  {
    if (!m_sink) return 0;
    flush_buffer(false);
    m_sink->flush();
    return 0;
  }

private:
  std::vector<char> m_buffer;
  std::ostream* m_sink = nullptr;
  bool m_compress = false;
  int m_level = Z_DEFAULT_COMPRESSION;
  bool m_z_active = false;
  z_stream m_zs;

  void flush_buffer(bool finish)
  {
    std::size_t n = static_cast<std::size_t>(pptr() - pbase());
    if (m_z_active)
    {
      char out[1 << 15];
      m_zs.next_in = reinterpret_cast<Bytef*>(pbase());
      m_zs.avail_in = static_cast<uInt>(n);
      int flush = finish ? Z_FINISH : Z_NO_FLUSH;
      int ret;
      do
      {
        m_zs.next_out = reinterpret_cast<Bytef*>(out);
        m_zs.avail_out = sizeof(out);
        ret = deflate(&m_zs, flush);
        if (ret == Z_STREAM_ERROR) throw std::runtime_error("gzip compression failed.");
        m_sink->write(out, sizeof(out) - m_zs.avail_out);
      } while (m_zs.avail_out == 0 || (finish && ret != Z_STREAM_END));
    }
    else if (n > 0)
      m_sink->write(pbase(), static_cast<std::streamsize>(n));
    setp(m_buffer.data(), m_buffer.data() + m_buffer.size());
  }
};

class filtering_ostream : public std::ostream
{
public:
  filtering_ostream() : std::ostream(nullptr) { rdbuf(&m_buf); }
  ~filtering_ostream() override { m_buf.detach(); }

  void push(const gzip_compressor& gz) { m_buf.set_compression(gz.level); }
  void push(std::ostream& sink) { m_buf.attach(sink); clear(); }
  void pop() { m_buf.detach(); }
  bool attached() const { return m_buf.attached(); }

private:
  filter_streambuf m_buf;
};

} // namespace samos

#endif
