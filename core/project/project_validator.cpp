#include "core/project/project_validator.hpp"

#include "core/math/mat3.hpp"
#include "core/math/quat.hpp"
#include "physics/mass_properties/mass_properties.hpp"

#include <fstream>
#include <map>
#include <set>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace warpcad::project {
namespace {

namespace fs = std::filesystem;
using validation::JsonValue;

enum class LinkCheckStatus {
    RegularOrDir,
    Missing,
    IsReparseOrSymlink,
    Error,
};

LinkCheckStatus inspect_no_follow(const fs::path& p, std::string& error_out) {
#ifdef _WIN32
    const DWORD attrs = GetFileAttributesW(p.c_str());
    if (attrs == INVALID_FILE_ATTRIBUTES) {
        const DWORD gle = GetLastError();
        if (gle == ERROR_FILE_NOT_FOUND || gle == ERROR_PATH_NOT_FOUND) {
            return LinkCheckStatus::Missing;
        }
        error_out = "cannot inspect path attributes (win32 error " + std::to_string(gle) + ")";
        return LinkCheckStatus::Error;
    }
    if ((attrs & FILE_ATTRIBUTE_REPARSE_POINT) != 0) {
        error_out = "path must not traverse symlink or reparse point";
        return LinkCheckStatus::IsReparseOrSymlink;
    }
    return LinkCheckStatus::RegularOrDir;
#else
    std::error_code ec;
    const fs::file_status st = fs::symlink_status(p, ec);
    if (ec) {
        if (ec == std::errc::no_such_file_or_directory) {
            return LinkCheckStatus::Missing;
        }
        error_out = "cannot inspect path status: " + ec.message();
        return LinkCheckStatus::Error;
    }
    if (st.type() == fs::file_type::not_found) {
        return LinkCheckStatus::Missing;
    }
    if (fs::is_symlink(st)) {
        error_out = "path must not traverse symlink";
        return LinkCheckStatus::IsReparseOrSymlink;
    }
    return LinkCheckStatus::RegularOrDir;
#endif
}

bool has_non_empty_string(const JsonValue& obj, std::string_view key, std::string* out = nullptr) {
    const JsonValue* v = obj.find(key);
    if (!v || !v->is_string() || v->as_string().empty()) {
        return false;
    }
    if (out) {
        *out = v->as_string();
    }
    return true;
}

bool read_vec3(const JsonValue& val, math::Vec3& out) {
    if (!val.is_array() || val.as_array().size() != 3) {
        return false;
    }
    const auto& a = val.as_array();
    if (!a[0].is_number() || !a[1].is_number() || !a[2].is_number()) {
        return false;
    }
    out = {a[0].as_number(), a[1].as_number(), a[2].as_number()};
    return out.is_finite();
}

bool read_quat_wxyz(const JsonValue& val, math::Quat& out) {
    if (!val.is_array() || val.as_array().size() != 4) {
        return false;
    }
    const auto& a = val.as_array();
    if (!a[0].is_number() || !a[1].is_number() || !a[2].is_number() || !a[3].is_number()) {
        return false;
    }
    out = {a[0].as_number(), a[1].as_number(), a[2].as_number(), a[3].as_number()};
    return out.is_finite();
}

bool read_mat3(const JsonValue& val, math::Mat3& out) {
    if (!val.is_array() || val.as_array().size() != 3) {
        return false;
    }
    for (std::size_t r = 0; r < 3; ++r) {
        const auto& row = val.as_array()[r];
        if (!row.is_array() || row.as_array().size() != 3) {
            return false;
        }
        for (std::size_t c = 0; c < 3; ++c) {
            if (!row.as_array()[c].is_number()) {
                return false;
            }
            out(r, c) = row.as_array()[c].as_number();
        }
    }
    return out.is_finite();
}

bool is_allowed_category(std::string_view cat) {
    return cat == "structure" || cat == "propulsion" || cat == "power" ||
           cat == "navigation" || cat == "thermal" || cat == "payload";
}

bool is_allowed_geometry_type(std::string_view t) {
    return t == "parametric" || t == "brep_ref";
}

bool is_allowed_tank_distribution(std::string_view t) {
    return t == "fixed_centroid_lumped" || t == "axial_settled";
}

bool is_path_within(const fs::path& root_canon, const fs::path& target_canon) {
    auto r = root_canon.begin();
    auto t = target_canon.begin();
    for (; r != root_canon.end(); ++r, ++t) {
        if (t == target_canon.end() || *r != *t) {
            return false;
        }
    }
    return true;
}

// iterative 3-color cycle detection across single-parent assembly graph
void check_parent_cycles(const std::set<std::string>& ids,
                         const std::map<std::string, std::string>& parent_of,
                         std::vector<std::string>& errors) {
    // 0 = unvisited, 1 = visiting, 2 = done
    std::map<std::string, int> color;
    for (const auto& start : ids) {
        if (color[start] != 0) {
            continue;
        }
        std::vector<std::string> chain;
        std::string cur = start;
        bool has_parent = true;
        while (has_parent) {
            const int state = color[cur];
            if (state == 1) {
                errors.push_back("parent_id cycle detected involving component: " + cur);
                break;
            }
            if (state == 2) {
                break;
            }
            color[cur] = 1;
            chain.push_back(cur);
            const auto it = parent_of.find(cur);
            if (it == parent_of.end()) {
                has_parent = false;
            } else {
                cur = it->second;
            }
        }
        for (const auto& node : chain) {
            color[node] = 2;
        }
    }
}

} // namespace

bool validate_asset_path(const fs::path& project_root,
                         std::string_view asset_path,
                         std::size_t max_asset_bytes,
                         bool allow_missing,
                         std::string& error_out) {
    if (asset_path.empty()) {
        error_out = "asset_path cannot be empty";
        return false;
    }
    if (asset_path.find('\0') != std::string_view::npos) {
        error_out = "asset_path contains null byte";
        return false;
    }
    if (asset_path.find(':') != std::string_view::npos) {
        error_out = "asset_path must not contain ':' (drive prefix or alternate data stream)";
        return false;
    }
    if (asset_path.front() == '/' || asset_path.front() == '\\') {
        error_out = "asset_path must be relative";
        return false;
    }

    const fs::path rel(asset_path);
    if (rel.is_absolute() || rel.has_root_name() || rel.has_root_directory()) {
        error_out = "asset_path must be relative";
        return false;
    }
    for (const auto& part : rel) {
        if (part == "..") {
            error_out = "asset_path must not traverse parent directories";
            return false;
        }
    }

    if (project_root.empty()) {
        return true;
    }

    std::error_code ec;
    const fs::path root_canon = fs::weakly_canonical(project_root, ec);
    if (ec) {
        error_out = "cannot canonicalize project root";
        return false;
    }

    // fail closed on any non-missing inspection error or reparse/symlink segment
    fs::path cur = root_canon;
    bool saw_missing = false;
    for (const auto& part : rel) {
        if (part == "." || part.empty()) {
            continue;
        }
        cur /= part;
        const LinkCheckStatus status = inspect_no_follow(cur, error_out);
        if (status == LinkCheckStatus::IsReparseOrSymlink || status == LinkCheckStatus::Error) {
            return false;
        }
        if (status == LinkCheckStatus::Missing) {
            saw_missing = true;
            break;
        }
    }

    if (saw_missing) {
        if (!allow_missing) {
            error_out = "asset file does not exist";
            return false;
        }
        return true;
    }

    const fs::path target_canon = fs::weakly_canonical(project_root / rel, ec);
    if (ec || !is_path_within(root_canon, target_canon)) {
        error_out = "asset_path escapes project root";
        return false;
    }

    const fs::file_status st = fs::symlink_status(target_canon, ec);
    if (ec) {
        error_out = "cannot verify asset file status: " + ec.message();
        return false;
    }
    if (!fs::is_regular_file(st)) {
        error_out = "asset_path must refer to a regular file";
        return false;
    }
    const auto sz = fs::file_size(target_canon, ec);
    if (ec || sz > max_asset_bytes) {
        error_out = "asset file exceeds size limit";
        return false;
    }
    return true;
}

ValidationReport validate_project_json(std::string_view json_text,
                                       const fs::path& project_root,
                                       const ProjectLimits& limits) {
    ValidationReport report;
    const auto parsed = validation::parse_json(json_text, limits.json);
    if (!parsed.ok) {
        report.errors.push_back("json parse error: " + parsed.error);
        return report;
    }

    const JsonValue& root = parsed.value;
    if (!root.is_object()) {
        report.errors.push_back("project root must be a json object");
        return report;
    }

    if (!has_non_empty_string(root, "schema_version", &report.schema_version)) {
        report.errors.push_back("missing or invalid schema_version");
        return report;
    }
    if (report.schema_version != "0.1.0") {
        report.errors.push_back("unsupported schema_version: " + report.schema_version);
        return report;
    }

    const JsonValue* proj = root.find("project");
    if (!proj || !proj->is_object()) {
        report.errors.push_back("missing project metadata object");
    } else {
        if (!has_non_empty_string(*proj, "id")) {
            report.errors.push_back("missing project.id");
        }
        if (!has_non_empty_string(*proj, "name")) {
            report.errors.push_back("missing project.name");
        }
        if (!has_non_empty_string(*proj, "reference_frame")) {
            report.errors.push_back("missing project.reference_frame");
        }
        if (const JsonValue* ep = proj->find("epoch_utc")) {
            if (!ep->is_string()) {
                report.errors.push_back("project.epoch_utc must be a string");
            }
        }
    }

    const JsonValue* comps = root.find("components");
    if (!comps || !comps->is_array()) {
        report.errors.push_back("missing components array");
        return report;
    }
    if (comps->as_array().size() > limits.max_components) {
        report.errors.push_back("components array exceeds max_components limit");
        return report;
    }
    if (comps->as_array().empty()) {
        report.errors.push_back("project must contain at least one component");
        return report;
    }

    std::set<std::string> ids;
    std::map<std::string, std::string> raw_parent_of;
    double total_dry_mass = 0.0;

    for (std::size_t i = 0; i < comps->as_array().size(); ++i) {
        const std::string prefix = "components[" + std::to_string(i) + "]: ";
        const JsonValue& c = comps->as_array()[i];
        if (!c.is_object()) {
            report.errors.push_back(prefix + "must be an object");
            continue;
        }

        std::string id;
        bool has_valid_id = false;
        if (!has_non_empty_string(c, "id", &id)) {
            report.errors.push_back(prefix + "missing id");
        } else if (!ids.insert(id).second) {
            report.errors.push_back(prefix + "duplicate component id: " + id);
        } else {
            has_valid_id = true;
        }

        if (const JsonValue* parent = c.find("parent_id")) {
            if (!parent->is_null()) {
                if (!parent->is_string() || parent->as_string().empty()) {
                    report.errors.push_back(prefix + "invalid parent_id");
                } else if (has_valid_id) {
                    raw_parent_of[id] = parent->as_string();
                }
            }
        }

        if (const JsonValue* nm = c.find("name")) {
            if (!nm->is_string()) {
                report.errors.push_back(prefix + "name must be a string");
            }
        }

        if (const JsonValue* en = c.find("enabled")) {
            if (!en->is_bool()) {
                report.errors.push_back(prefix + "enabled must be a boolean");
            }
        }

        std::string cat;
        if (!has_non_empty_string(c, "category", &cat) || !is_allowed_category(cat)) {
            report.errors.push_back(prefix + "invalid category");
        }

        if (const JsonValue* geom = c.find("geometry")) {
            if (!geom->is_object()) {
                report.errors.push_back(prefix + "geometry must be an object");
            } else {
                if (const JsonValue* gt = geom->find("type")) {
                    if (!gt->is_string() || !is_allowed_geometry_type(gt->as_string())) {
                        report.errors.push_back(prefix + "invalid geometry.type");
                    }
                }
                if (const JsonValue* ap = geom->find("asset_path")) {
                    if (!ap->is_null()) {
                        if (!ap->is_string()) {
                            report.errors.push_back(prefix + "geometry.asset_path must be string or null");
                        } else {
                            std::string path_err;
                            if (!validate_asset_path(project_root, ap->as_string(),
                                                     limits.max_asset_bytes,
                                                     limits.allow_missing_assets, path_err)) {
                                report.errors.push_back(prefix + path_err);
                            }
                        }
                    }
                }
            }
        }

        const JsonValue* xf = c.find("transform");
        if (!xf || !xf->is_object()) {
            report.errors.push_back(prefix + "missing transform object");
        } else {
            math::Vec3 pos;
            const JsonValue* pval = xf->find("position_m");
            if (!pval || !read_vec3(*pval, pos)) {
                report.errors.push_back(prefix + "invalid transform.position_m");
            }
            math::Quat q;
            const JsonValue* qval = xf->find("orientation_quat_wxyz");
            if (!qval || !read_quat_wxyz(*qval, q) || !q.is_unit(limits.quat_tolerance)) {
                report.errors.push_back(prefix + "invalid or non-unit orientation_quat_wxyz");
            }
        }

        const JsonValue* mp = c.find("mass_properties");
        if (!mp || !mp->is_object()) {
            report.errors.push_back(prefix + "missing mass_properties object");
        } else {
            const JsonValue* dm = mp->find("dry_mass_kg");
            const JsonValue* pm = mp->find("propellant_mass_kg");
            if (!dm || !dm->is_number() || dm->as_number() < 0.0) {
                report.errors.push_back(prefix + "invalid dry_mass_kg");
            } else {
                total_dry_mass += dm->as_number();
                if (!std::isfinite(total_dry_mass)) {
                    report.errors.push_back(prefix + "total dry mass overflow");
                    return report;
                }
            }
            if (pm && (!pm->is_number() || pm->as_number() < 0.0)) {
                report.errors.push_back(prefix + "invalid propellant_mass_kg");
            }
            if (const JsonValue* td = mp->find("tank_distribution")) {
                if (!td->is_string() || !is_allowed_tank_distribution(td->as_string())) {
                    report.errors.push_back(prefix + "invalid mass_properties.tank_distribution");
                }
            }

            math::Mat3 inertia;
            const JsonValue* iv = mp->find("inertia_tensor_kg_m2");
            if (!iv || !read_mat3(*iv, inertia)) {
                report.errors.push_back(prefix + "invalid inertia_tensor_kg_m2");
            } else {
                const physics::MassProperties check{
                    (dm && dm->is_number()) ? dm->as_number() : 0.0,
                    {},
                    inertia,
                };
                if (!check.is_valid_inertia()) {
                    report.errors.push_back(prefix + "inertia tensor violates symmetry, zero-mass consistency, or triangle inequality");
                }
            }
        }
    }

    std::map<std::string, std::string> resolved_parent_of;
    for (const auto& [child, pid] : raw_parent_of) {
        if (ids.find(pid) == ids.end()) {
            report.errors.push_back("unresolved parent_id reference: " + pid);
        } else {
            resolved_parent_of[child] = pid;
        }
    }
    check_parent_cycles(ids, resolved_parent_of, report.errors);

    if (!std::isfinite(total_dry_mass) || total_dry_mass <= 0.0) {
        report.errors.push_back("total spacecraft dry mass must be finite and greater than zero");
    }

    report.component_count = comps->as_array().size();
    report.total_dry_mass_kg = total_dry_mass;
    report.ok = report.errors.empty();
    return report;
}

ValidationReport validate_project_file(const fs::path& file_path, const ProjectLimits& limits) {
    ValidationReport report;
    std::string link_err;
    const LinkCheckStatus link_status = inspect_no_follow(file_path, link_err);
    if (link_status == LinkCheckStatus::Missing) {
        report.errors.push_back("project file does not exist");
        return report;
    }
    if (link_status == LinkCheckStatus::IsReparseOrSymlink || link_status == LinkCheckStatus::Error) {
        report.errors.push_back(link_err);
        return report;
    }

    std::error_code ec;
    const fs::file_status st = fs::symlink_status(file_path, ec);
    if (ec || !fs::is_regular_file(st)) {
        report.errors.push_back("project path must be a regular file");
        return report;
    }
    const auto sz = fs::file_size(file_path, ec);
    if (ec || sz > limits.json.max_bytes) {
        report.errors.push_back("project file exceeds max_bytes limit");
        return report;
    }

    std::ifstream in(file_path, std::ios::binary);
    if (!in) {
        report.errors.push_back("cannot open project file");
        return report;
    }
    std::string content(static_cast<std::size_t>(sz), '\0');
    if (sz > 0 && !in.read(content.data(), static_cast<std::streamsize>(sz))) {
        report.errors.push_back("failed reading project file");
        return report;
    }

    const fs::path root = file_path.parent_path().empty() ? fs::path(".") : file_path.parent_path();
    return validate_project_json(content, root, limits);
}

} // namespace warpcad::project
