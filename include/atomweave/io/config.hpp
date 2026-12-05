#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <tomlplusplus/toml.hpp>
#include <vector>

namespace atomweave::io
{

template <typename TReal> struct SimulationConfig
{
    std::size_t steps;
    TReal dt;
    TReal mass;
    std::string precision;
    std::string kernel;

    TReal box_length;

    std::string interaction_model;
    TReal sigma;
    TReal epsilon;
    TReal cutoff;

    TReal search_radius;

    std::vector<std::string> cluster_types;
    std::vector<std::array<TReal, 3>> cluster_centers;
    std::vector<TReal> cluster_radii;
    std::vector<std::size_t> particles_per_diameter;
    std::vector<TReal> temperatures;
    std::vector<std::array<TReal, 3>> bulk_velocities;
    std::vector<std::uint64_t> seeds;

    std::string output_directory;
    std::string output_name;
    std::size_t csv_interval;
    std::size_t xyz_interval;
};

template <typename TReal> SimulationConfig<TReal> read_config(std::string_view path)
{
    const toml::table table = toml::parse_file(path);

    SimulationConfig<TReal> config{};

    const auto sim = table["simulation"];

    config.steps = sim["steps"].value<std::size_t>().value();
    config.dt = sim["dt"].value<TReal>().value();
    config.mass = sim["mass"].value<TReal>().value();
    config.precision = sim["precision"].value<std::string>().value();
    config.kernel = sim["kernel"].value<std::string>().value();

    config.box_length = table["domain"]["length"].value<TReal>().value();

    const auto interaction = table["interaction"];

    config.interaction_model = interaction["model"].value<std::string>().value();
    config.sigma = interaction["sigma"].value<TReal>().value();
    config.epsilon = interaction["epsilon"].value<TReal>().value();
    config.cutoff = interaction["cutoff"].value<TReal>().value();

    config.search_radius = table["spatial"]["search_radius"].value<TReal>().value();

    const auto *clusters = table["initialization"]["clusters"].as_array();

    if (!clusters)
        throw std::bad_optional_access{};

    for (const auto &node : *clusters)
    {
        const toml::node_view<const toml::node> cluster{node};

        config.cluster_types.push_back(cluster["type"].value<std::string>().value());

        config.cluster_centers.push_back({cluster["center"][0].value<TReal>().value(),
                                          cluster["center"][1].value<TReal>().value(),
                                          cluster["center"][2].value<TReal>().value()});

        config.cluster_radii.push_back(cluster["radius"].value<TReal>().value());

        config.particles_per_diameter.push_back(
            cluster["particles_per_diameter"].value<std::size_t>().value());

        config.temperatures.push_back(cluster["temperature"].value<TReal>().value());

        config.bulk_velocities.push_back(
            {cluster["bulk_velocity"][0].value<TReal>().value(),
             cluster["bulk_velocity"][1].value<TReal>().value(),
             cluster["bulk_velocity"][2].value<TReal>().value()});

        config.seeds.push_back(cluster["seed"].value<std::uint64_t>().value());
    }

    const auto output = table["output"];

    config.output_directory = output["directory"].value<std::string>().value();
    config.output_name = output["name"].value<std::string>().value();
    config.csv_interval = output["csv_interval"].value<std::size_t>().value();
    config.xyz_interval = output["xyz_interval"].value<std::size_t>().value();

    return config;
}

} // namespace atomweave::io
