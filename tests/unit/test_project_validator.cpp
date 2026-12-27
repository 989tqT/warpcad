#include "core/project/project_validator.hpp"
#include "core/validation/json.hpp"

#include <cstdint>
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
        "tank_distribution": "fixed_centroid_lumped",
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

void test_schema_and_cycle_checks() {
    const std::string bad_quat = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [2,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(bad_quat).ok, "reject non-unit quaternion");

    const std::string bad_mass = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": -5, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(bad_mass).ok, "reject negative mass");

    const std::string bad_geom = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure", "geometry": "not_an_object",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(bad_geom).ok, "reject non-object geometry");

    const std::string bad_geom_type = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "structure", "geometry": { "type": "mesh_slop" },
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(bad_geom_type).ok, "reject invalid geometry.type");

    const std::string bad_tank = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "category": "propulsion",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": {
          "dry_mass_kg": 10,
          "tank_distribution": "full_cfd_slosh",
          "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]]
        }
      }]
    })";
    expect_true(!validate_project_json(bad_tank).ok, "reject invalid tank_distribution");

    const std::string bad_enabled = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I", "epoch_utc": 12345 },
      "components": [{
        "id": "c1", "category": "structure", "enabled": "yes",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    const auto bad_en_rep = validate_project_json(bad_enabled);
    expect_true(!bad_en_rep.ok && bad_en_rep.errors.size() >= 2, "reject bad enabled and epoch_utc types");

    const std::string bad_ver = R"({
      "schema_version": "9.9.9",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": []
    })";
    expect_true(!validate_project_json(bad_ver).ok, "reject unsupported schema version");

    const std::string bad_parent = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "c1", "parent_id": "missing", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(bad_parent).ok, "reject unresolved parent_id");

    // self-cycle a -> a
    const std::string self_cycle = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [{
        "id": "A", "parent_id": "A", "category": "structure",
        "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
        "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] }
      }]
    })";
    expect_true(!validate_project_json(self_cycle).ok, "reject self-cycle parent_id");

    // 3-node cycle a -> b -> c -> a
    const std::string tri_cycle = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [
        { "id": "A", "parent_id": "C", "category": "structure",
          "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
          "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] } },
        { "id": "B", "parent_id": "A", "category": "structure",
          "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
          "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] } },
        { "id": "C", "parent_id": "B", "category": "structure",
          "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
          "mass_properties": { "dry_mass_kg": 10, "inertia_tensor_kg_m2": [[1,0,0],[0,1,0],[0,0,1]] } }
      ]
    })";
    expect_true(!validate_project_json(tri_cycle).ok, "reject 3-node parent cycle");

    // aggregate total dry mass overflow from two finite components
    const std::string mass_overflow = R"({
      "schema_version": "0.1.0",
      "project": { "id": "p", "name": "n", "reference_frame": "F_I" },
      "components": [
        { "id": "A", "category": "structure",
          "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
          "mass_properties": { "dry_mass_kg": 1e308, "inertia_tensor_kg_m2": [[0,0,0],[0,0,0],[0,0,0]] } },
        { "id": "B", "category": "structure",
          "transform": { "position_m": [0,0,0], "orientation_quat_wxyz": [1,0,0,0] },
          "mass_properties": { "dry_mass_kg": 1e308, "inertia_tensor_kg_m2": [[0,0,0],[0,0,0],[0,0,0]] } }
      ]
    })";
    expect_true(!validate_project_json(mass_overflow).ok, "reject aggregate dry mass overflow");
}

void test_json_utf8_numbers_and_fuzz() {
    expect_true(!parse_json(R"({"a": 1, "a": 2})").ok, "reject duplicate json keys");
    expect_true(!parse_json(R"({"a": 1} junk)").ok, "reject trailing json garbage");

    // locale-independent from_chars numeric tests
    const auto sci = parse_json(R"(-1.25e-12)");
    expect_true(sci.ok && sci.value.is_number(), "accept scientific notation");
    expect_true(!parse_json(R"(1e500)").ok, "reject numeric overflow");
    expect_true(!parse_json(R"(1e-500)").ok, "reject numeric underflow out of range");

    // valid multi-byte utf-8 (vietnamese + euro + 4-byte emoji)
    expect_true(parse_json("\"\xC4\x91\xE1\xBB\x99ng c\xC6\xA1 \xE2\x82\xAC \xF0\x9F\x9A\x80\"").ok,
                "accept valid utf-8");
    // invalid raw utf-8 sequences
    expect_true(!parse_json("\"\xC0\xAF\"").ok, "reject overlong 2-byte utf-8");
    expect_true(!parse_json("\"\xE0\x80\xAF\"").ok, "reject overlong 3-byte utf-8");
    expect_true(!parse_json("\"\xED\xA0\x80\"").ok, "reject utf-8 encoded surrogate");
    expect_true(!parse_json("\"\xF5\x80\x80\x80\"").ok, "reject utf-8 > U+10FFFF");
    expect_true(!parse_json("\"\x80\"").ok, "reject lone continuation byte");
    expect_true(!parse_json("\"\xC2\"").ok, "reject truncated utf-8");

    // deterministic parser mutation stress test (not coverage-guided fuzzing)
    std::uint32_t state = 0x5EED1234u;
    auto next_u32 = [&]() {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        return state;
    };
    const char alphabet[] = "{}[],:\"\\0123456789.-+eEtfnru\x80\xC0\xED\xFF \n";
    constexpr std::size_t kAlphaLen = sizeof(alphabet) - 1;
    JsonLimits flim;
    flim.max_depth = 16;
    flim.max_nodes = 256;
    for (int i = 0; i < 2000; ++i) {
        const std::size_t len = 1 + (next_u32() % 48);
        std::string sample;
        sample.reserve(len);
        for (std::size_t j = 0; j < len; ++j) {
            sample.push_back(alphabet[next_u32() % kAlphaLen]);
        }
        (void)parse_json(sample, flim);
    }
    expect_true(true, "deterministic mutation stress test completed");
}

void test_limits_and_paths() {
    std::string deep;
    for (int i = 0; i < 40; ++i) deep += "[";
    deep += "0";
    for (int i = 0; i < 40; ++i) deep += "]";
    JsonLimits lim;
    lim.max_depth = 16;
    expect_true(!parse_json(deep, lim).ok, "reject deeply nested json");

    lim.max_bytes = 32;
    expect_true(!parse_json(std::string(64, ' '), lim).ok, "reject oversize json");

    std::string err;
    expect_true(!validate_asset_path({}, "../secret.step", 1024, true, err), "reject parent traversal");
    expect_true(!validate_asset_path({}, "assets/../../etc/passwd", 1024, true, err), "reject nested traversal");
    expect_true(!validate_asset_path({}, "/abs/path.step", 1024, true, err), "reject unix absolute path");
    expect_true(!validate_asset_path({}, "C:/windows/system32/cmd.exe", 1024, true, err), "reject drive letter path");
    expect_true(!validate_asset_path({}, "assets/hull.step:hidden_stream", 1024, true, err), "reject windows ads path");
    expect_true(validate_asset_path({}, "assets/hull_v1.step", 1024, true, err), "accept relative asset path");

    // on-disk asset validation: allow_missing policy and directory rejection
    const fs::path root = fs::temp_directory_path() / "warpcad_validator_test_dir";
    std::error_code ec;
    fs::remove_all(root, ec);
    fs::create_directories(root / "assets", ec);

    expect_true(validate_asset_path(root, "assets/missing.step", 1024, true, err),
                "missing asset allowed when policy enables");
    expect_true(!validate_asset_path(root, "assets/missing.step", 1024, false, err),
                "missing asset rejected when policy forbids");
    expect_true(!validate_asset_path(root, "assets", 1024, true, err),
                "directory rejected as asset file");

    const fs::path asset_file = root / "assets" / "hull.step";
    {
        std::ofstream out(asset_file, std::ios::binary);
        out << "STEPDATA";
    }
    expect_true(validate_asset_path(root, "assets/hull.step", 1024, false, err),
                "existing regular asset accepted");
    expect_true(!validate_asset_path(root, "assets/hull.step", 4, false, err),
                "oversize regular asset rejected");

    const fs::path proj_file = root / "project.json";
    {
        std::ofstream out(proj_file, std::ios::binary);
        out << kValidProject;
    }
    ProjectLimits plim;
    plim.json.max_bytes = 16;
    expect_true(!validate_project_file(proj_file, plim).ok, "reject oversize project file on disk");
    expect_true(validate_project_file(proj_file).ok, "accept valid project file on disk");

    // real junction (windows) or directory symlink (posix) traversal test
    const fs::path outside = fs::temp_directory_path() / "warpcad_validator_outside_dir";
    fs::remove_all(outside, ec);
    fs::create_directories(outside, ec);
    {
        std::ofstream out(outside / "secret.step", std::ios::binary);
        out << "SECRET";
    }
    const fs::path link_path = root / "assets" / "link";
#ifdef _WIN32
    const std::string cmd = "cmd /c mklink /J \"" + link_path.string() + "\" \"" + outside.string() + "\" >nul 2>&1";
    const int rc = std::system(cmd.c_str());
    if (rc == 0) {
        expect_true(!validate_asset_path(root, "assets/link/secret.step", 1024, true, err),
                    "reject windows ntfs junction escape");
        fs::remove(link_path, ec);
    } else {
        std::cerr << "FAIL [could not create windows junction for test, rc=" << rc << "]\n";
        ++g_failures;
    }
#else
    fs::create_directory_symlink(outside, link_path, ec);
    if (!ec) {
        expect_true(!validate_asset_path(root, "assets/link/secret.step", 1024, true, err),
                    "reject posix directory symlink escape");
        fs::remove(link_path, ec);
    } else {
        std::cerr << "FAIL [could not create posix symlink for test: " << ec.message() << "]\n";
        ++g_failures;
    }
#endif
    fs::remove_all(outside, ec);
    fs::remove_all(root, ec);
}

} // namespace

int main() {
    test_valid_project();
    test_schema_and_cycle_checks();
    test_json_utf8_numbers_and_fuzz();
    test_limits_and_paths();
    if (g_failures > 0) {
        std::cerr << g_failures << " test failure(s)\n";
        return EXIT_FAILURE;
    }
    std::cout << "PASS: test_project_validator\n";
    return EXIT_SUCCESS;
}
