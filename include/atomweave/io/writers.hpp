#pragma once

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iosfwd>
#include <limits>
#include <string>
#include <utility>
#include "diagnostics/observables.hpp"
#include "simulation/simulation.hpp"


namespace atomweave::io
{

inline void write_observables_header(std::ostream &ofstream)
{
    ofstream
        << "step,time,kinetic_energy,potential_energy,total_energy,temperature,px,py,"
           "pz\n";
}

template <typename TReal, typename... Types>
static void write_observables(std::ofstream &ofstream,
                              const simulation::Simulation<TReal, Types...> &simulation)
{
    diagnostics::Observables<TReal> observables = simulation.observables();

    ofstream << std::setprecision(std::numeric_limits<TReal>::max_digits10)
             << simulation.step_count() << "," << simulation.time() << ","
             << observables.kinetic_energy << "," << simulation.potential_energy() << ","
             << observables.total_energy << "," << observables.temperature << ","
             << observables.momentum[0] << "," << observables.momentum[1] << ","
             << observables.momentum[2] << "\n";
}

template <typename TReal, typename... Types>
static void write_xyz_frame(std::ostream &ofstream,
                            const simulation::Simulation<TReal, Types...> &simulation)
{
    TReal L = simulation.domain().side_length();
    const auto &state_ = simulation.state();

    ofstream << std::setprecision(std::numeric_limits<TReal>::max_digits10)
             << state_.size() << "\n"
             << "Lattice=" << "\"" << L << " 0 0 0 " << L << " 0 0 0 " << L << "\" "
             << "Properties=species:S:1:pos:R:3 " << "pbc=\"T T T\""
             << " Step=" << simulation.step_count() << " Time=" << simulation.time()
             << "\n";

    for (std::size_t i = 0; i < state_.size(); ++i)
    {
        ofstream << "Ar " << state_.position.x[i] << " " << state_.position.y[i] << " "
                 << state_.position.z[i] << "\n";
    }
}

class RunOutput
{
    std::filesystem::path case_path_;
    std::ofstream csv_file_;
    std::ofstream xyz_file_;
    std::filesystem::path output_path_;
    std::string case_name_;
    std::size_t csv_interval_;
    std::size_t xyz_interval_;
    bool csv_enabled_;
    bool xyz_enabled_;

  public:
    explicit RunOutput(std::filesystem::path output_path, std::string case_name,
                       bool csv_enabled = true, bool xyz_enabled = true,
                       std::size_t csv_interval = 1, std::size_t xyz_interval = 1)

        : output_path_(std::move(output_path)), case_name_(std::move(case_name)),
          csv_interval_(csv_interval), xyz_interval_(xyz_interval),
          csv_enabled_(csv_enabled), xyz_enabled_(xyz_enabled)
    {
        case_path_ = output_path_ / case_name_;
        std::filesystem::create_directories(case_path_);

        if (!std::filesystem::exists(case_path_) ||
            !std::filesystem::is_directory(case_path_))
        {
            throw std::runtime_error("Writer failed to case directory");
        }

        if (csv_enabled)
        {
            std::ofstream csv_file(case_path_ / "observables.csv");
            if (!csv_file.is_open())
            {
                throw std::runtime_error("Writer failed to open observables.csv");
            }
            csv_file_ = std::move(csv_file);
            write_observables_header(csv_file_);
        }

        if (xyz_enabled)
        {
            std::ofstream xyz_file(case_path_ / "trajectory.xyz");
            if (!xyz_file.is_open())
            {
                throw std::runtime_error("Writer failed to open trajectory.csv");
            }
            xyz_file_ = std::move(xyz_file);
        }
    }

    [[nodiscard]] const std::filesystem::path &run_path() const
    {
        return case_path_;
    }

    template <typename TReal, typename... Types>
    void write(const simulation::Simulation<TReal, Types...> &simulation)
    {
        auto step = simulation.step_count();

        if (csv_enabled_ && csv_interval_ != 0 && step % csv_interval_ == 0)
        {
            write_observables(csv_file_, simulation);
        }
        if (xyz_enabled_ && xyz_interval_ != 0 && step % xyz_interval_ == 0)
        {
            write_xyz_frame(xyz_file_, simulation);
        }
    }
};


} // namespace atomweave::io
