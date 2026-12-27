#pragma once

#include "core/validation/json.hpp"

#include <cstddef>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace warpcad::project {

struct ProjectLimits {
    validation::JsonLimits json{};
    std::size_t max_components = 4096;
    std::size_t max_asset_bytes = 64ULL * 1024ULL * 1024ULL;
    double quat_tolerance = 1e-9;
    bool allow_missing_assets = true;
};

struct ValidationReport {
    bool ok = false;
    std::string schema_version{};
    std::size_t component_count = 0;
    double total_dry_mass_kg = 0.0;
    std::vector<std::string> errors{};
};

// validate relative asset path against traversal, windows alternate data streams,
// symlinks, and windows reparse points.
// contract:
// - when project_root is empty, only lexical validation runs (no filesystem/symlink inspection).
// - untrusted imports must pass a real project_root and should set allow_missing_assets = false.
// - this check does not prevent toctou; asset loaders must open files handle-relative no-follow.
bool validate_asset_path(const std::filesystem::path& project_root,
                         std::string_view asset_path,
                         std::size_t max_asset_bytes,
                         bool allow_missing,
                         std::string& error_out);

// validate project json text against warpcad v0.1 schema rules and parent graph acyclicity
ValidationReport validate_project_json(std::string_view json_text,
                                       const std::filesystem::path& project_root = {},
                                       const ProjectLimits& limits = {});

// validate project json file from disk with size limit and symlink/reparse rejection
ValidationReport validate_project_file(const std::filesystem::path& file_path,
                                       const ProjectLimits& limits = {});

} // namespace warpcad::project
