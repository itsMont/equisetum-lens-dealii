// ---------------------------------------------------------------------
//  Equisetum LENS project -- small output helpers shared by all steps
//
//  * PVDWriter: keeps a ParaView ".pvd" collection file up to date, so a
//    whole time series can be opened in ParaView with a single click and
//    the "time" slider shows physical (non-dimensional) time.
//  * CSVWriter: tiny helper for time-series tables read by the Python
//    plotting scripts in scripts/.
// ---------------------------------------------------------------------
#pragma once

#include <deal.II/base/data_out_base.h>

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace Equisetum
{
  using namespace dealii;

  inline void ensure_directory(const std::string &dir)
  {
    std::filesystem::create_directories(dir);
  }

  class PVDWriter
  {
  public:
    PVDWriter() = default;
    PVDWriter(const std::string &directory, const std::string &basename)
      : directory(directory)
      , basename(basename)
    {}

    void reset(const std::string &dir, const std::string &base)
    {
      directory = dir;
      basename  = base;
      records.clear();
    }

    // Returns the file name (relative to the directory) that the caller
    // should write the .vtu data to, and registers it in the .pvd file.
    std::string next_filename(const double time)
    {
      std::ostringstream name;
      name << basename << "-" << std::setw(5) << std::setfill('0')
           << records.size() << ".vtu";
      records.emplace_back(time, name.str());
      std::ofstream pvd(directory + "/" + basename + ".pvd");
      DataOutBase::write_pvd_record(pvd, records);
      return name.str();
    }

    std::string full_path(const std::string &filename) const
    {
      return directory + "/" + filename;
    }

  private:
    std::string                                 directory = ".";
    std::string                                 basename  = "solution";
    std::vector<std::pair<double, std::string>> records;
  };


  class CSVWriter
  {
  public:
    CSVWriter() = default;
    CSVWriter(const std::string &filename, const std::vector<std::string> &header)
    {
      open(filename, header);
    }

    void open(const std::string &filename, const std::vector<std::string> &header)
    {
      file.open(filename);
      file << std::setprecision(12);
      for (unsigned int i = 0; i < header.size(); ++i)
        file << header[i] << (i + 1 < header.size() ? "," : "\n");
      file.flush();
    }

    void row(const std::vector<double> &values)
    {
      for (unsigned int i = 0; i < values.size(); ++i)
        file << values[i] << (i + 1 < values.size() ? "," : "\n");
      file.flush();
    }

  private:
    std::ofstream file;
  };

} // namespace Equisetum
