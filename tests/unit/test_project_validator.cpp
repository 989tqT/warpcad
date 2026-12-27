#include "core/project/project_validator.hpp"
#include "core/validation/json.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace {

namespace fs = std::filesystem;
using warpcad::project::ProjectLimits;
using warpcad::project::validate_asset_path;
using warpcad::project::validate_project_file;
using warpcad::project::validate_project_json;
using warpcad::validation::JsonLimits;
using warpcad::validation::parse_json;

int g_failures = 0;

void expect_true(bool cond, const char* label) {
    if (!cond) {
        std::cerr << "FAIL [" << label << "]\n";
        ++g_failures;
    }
}

const char* kValidProject = R"({
  "schema_version": "0.1.0",
  "project": {
    "id": "proj-001",
    "name": "Orbiter Demo",
    "epoch_utc": "2026-01-01T00:00:00Z",
    "reference_frame": "F_I"
  },
  "components": [
    {
      "id": "hull-1",
      "parent_id": null,
      "name": "Main Hull",
      "category": "structure",
      "enabled": true,
      "geometry": { "type": "parametric", "asset_path": "assets/hull.step" },
      "transform": {
        "position_m": [0.0, 0.0, 0.0],
        "orientation_quat_wxyz": [1.0, 0.0, 0.0, 0.0]
      },
      "mass_properties": {
        "dry_mass_kg": 800.0,
        "propellant_mass_kg": 0.0,
        "inertia_tensor_kg_m2": [
          [120.0, 0.0, 0.0],
          [0.0, 120.0, 0.0],
          [0.0, 0.0, 90.0]
        ]
      }
    }
  ]
})";

void test_valid_project() {
    const auto rep = validate_project_json(kValidProject);
    expect_true(rep.ok, "valid project accepted");
    expect_true(rep.component_count == 1, "component count = 1");
    expect_true(rep.total_dry_mass_kg == 800.0, "total dry mass = 800");
}

void test_invalid_inputs() {
    // non-unit quaternion
    const std::string bad_quat = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [2,0,0,0] },
        "mass_properties": {
          "dry_mass_kg": 10,
          "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]]
        }
      }]
    })";
    expect_true(!validate_project_json(bad_quat).ok, "reject non-unit quaternion");

    // negative mass
    const std::string bad_mass = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": {
          "dry_mass_kg": -5,
          "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]]
        }
      }]
    })";
    expect_true(!validate_project_json(bad_mass).ok, "reject negative mass");

    // unsupported schema version
    const std::string bad_ver = R"({
      "schema_version": "9.9.9",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": []
    })";
    expect_true(!validate_project_json(bad_ver).ok, "reject unsupported schema version");

    // duplicate json keys
    expect_true(!parse_json(R"({"a": 1, "a": 2})").ok, "reject duplicate json keys");

    // trailing garbage
    expect_true(!parse_json(R"({"a": 1} junk)").ok, "reject trailing json garbage");

    // unresolved parent_id
    const std::string bad_parent = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "parent_id": "missing", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": {
          "dry_mass_kg": 10,
          "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]]
        }
      }]
    })";
    expect_true(!validate_project_json(bad_parent).ok, "reject unresolved parent_id");
}

void test_limits_and_path_traversal() {
    // deeply nested json rejected
    std::string deep;
    for (int i = 0; i < 40; ++i) deep += "[";
    deep += "0";
    for (int i = 0; i < 40; ++i) deep += "]";
    JsonLimits lim;
    lim.max_depth = 16;
    expect_true(!parse_json(deep, lim).ok, "reject deeply nested json");

    // byte size limit rejected
    lim.max_bytes = 32;
    expect_true(!parse_json(std::string(64, ' '), lim).ok, "reject oversize json");

    // asset path traversal checks
    std::string err;
    expect_true(!validate_asset_path({}, "../secret.step", 1024, err), "reject parent traversal");
    expect_true(!validate_asset_path({}, "assets/../../etc/passwd", 1024, err), "reject nested traversal");
    expect_true(!validate_asset_path({}, "/abs/path.step", 1024, err), "reject unix absolute path");
    expect_true(!validate_asset_path({}, "C:/windows/system32/cmd.exe", 1024, err), "reject drive letter path");
    expect_true(validate_asset_path({}, "assets/hull_v1.step", 1024, err), "accept relative asset path");

    // file size enforcement on disk
    const fs::path tmp = fs::temp_directory_path() / "warpcad_test_project_tmp.json";
    {
        std::ofstream out(tmp, std::ios::binary);
        out << kValidProject;
    }
    ProjectLimits plim;
    plim.json.max_bytes = 16;
    expect_true(!validate_project_file(tmp, plim).ok, "reject oversize project file on disk");
    expect_true(validate_project_file(tmp).ok, "accept valid project file on disk");
    std::error_code ec;
    fs::remove(tmp, ec);
}

} // namespace

int main() {
    test_valid_project();
    test_invalid_inputs();
    test_limits_and_path_traversal();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_project_validator\n";
    return EXIT_SUCCESS;
}
