#ifndef slic3r_CutUtils_hpp_
#define slic3r_CutUtils_hpp_

#include "enum_bitmask.hpp"
#include "Point.hpp"
#include "Model.hpp"
#include "Polyline.hpp"
#include "TriangleMesh.hpp"

#include <array>
#include <optional>
#include <vector>

namespace Slic3r {

using ModelObjectPtrs = std::vector<ModelObject*>;

// A connector hole reaches this far out of the cut face, so the face is open instead of covered by a coplanar skin.
inline constexpr double CONNECTOR_HOLE_OVERLAP = 0.05;

// Hole dimensions for a metric screw, in mm.
struct ScrewSize
{
    const char* name;
    float       diameter;
    float       clearance;     // through hole, ISO 273 medium fit
    float       head;          // cap head, ISO 4762
    float       nut;           // hex nut across flats, ISO 4032
    float       insert;        // hole for a heat-set insert
    float       insert_length;
};

// Insert sizes differ between makers; these are the common ones, and the size tolerance adjusts the hole.
inline constexpr std::array<ScrewSize, 7> SCREW_SIZES = {{
    { "M2",   2.0f, 2.4f,  3.8f,  4.0f, 3.2f,  4.0f },
    { "M2.5", 2.5f, 2.9f,  4.5f,  5.0f, 4.0f,  5.7f },
    { "M3",   3.0f, 3.4f,  5.5f,  5.5f, 4.0f,  5.7f },
    { "M4",   4.0f, 4.5f,  7.0f,  7.0f, 5.6f,  8.1f },
    { "M5",   5.0f, 5.5f,  8.5f,  8.0f, 6.4f,  9.5f },
    { "M6",   6.0f, 6.6f, 10.0f, 10.0f, 8.0f, 12.7f },
    { "M8",   8.0f, 9.0f, 13.0f, 13.0f, 9.7f, 12.7f },
}};

const ScrewSize& nearest_screw_size(float diameter);
// Radius of the widest hole the screw needs, seen along its axis.
double           screw_footprint_radius(CutConnectorType type, const ScrewSize& size, double tolerance);
// How far below the cut plane the lower part must reach to hold the screw.
double           screw_depth_below(CutConnectorType type, const ScrewSize& size, double depth);
// The holes of a screw joint around the cut plane at Z = 0: the head sits depth above the plane, in a pocket open up
// to top. Below there is the hole for the insert, or a nut depth below the plane, in a pocket open down to bottom.
indexed_triangle_set its_make_screw_hole(CutConnectorType type, const ScrewSize& size, double depth, double tolerance, double top, double bottom);

enum class ModelObjectCutAttribute : int { KeepUpper, KeepLower, KeepAsParts, FlipUpper, FlipLower, PlaceOnCutUpper, PlaceOnCutLower, CreateDowels, InvalidateCutInfo, KeepPaint };
using ModelObjectCutAttributes = enum_bitmask<ModelObjectCutAttribute>;
ENABLE_ENUM_BITMASK_OPERATORS(ModelObjectCutAttribute);


class Cut {

    Model                       m_model;
    int                         m_instance;
    const Transform3d           m_cut_matrix;
    ModelObjectCutAttributes    m_attributes;

    void post_process(ModelObject* object, ModelObjectPtrs& objects, bool keep, bool place_on_cut, bool flip);
    void post_process(ModelObject* upper_object, ModelObject* lower_object, ModelObjectPtrs& objects);
    void finalize(const ModelObjectPtrs& objects, const std::vector<std::optional<TriangleSelector::SavedPainting>>& saved_paintings);

public:

    Cut(const ModelObject* object, int instance, const Transform3d& cut_matrix, 
        ModelObjectCutAttributes attributes = ModelObjectCutAttribute::KeepUpper |
                                              ModelObjectCutAttribute::KeepLower |
                                              ModelObjectCutAttribute::KeepAsParts );
    ~Cut() { m_model.clear_objects(); }

    struct Groove
    {
        float depth{ 0.f };
        float width{ 0.f };
        float flaps_angle{ 0.f };
        float angle{ 0.f };
        float depth_init{ 0.f };
        float width_init{ 0.f };
        float flaps_angle_init{ 0.f };
        float angle_init{ 0.f };
        float depth_tolerance{ 0.1f };
        float width_tolerance{ 0.1f };
    };

    struct Part
    {
        bool selected;
        bool is_modifier;
    };

    const ModelObjectPtrs& perform_with_plane();
    const ModelObjectPtrs& perform_by_contour(const ModelObject* src_object, std::vector<Part> parts, int dowels_count);
    const ModelObjectPtrs& perform_with_groove(const Groove&      groove,
                                               const Transform3d& rotation_m,
                                               const int          groove_count,
                                               const float        groove_gap,
                                               const float        m_radius,
                                               bool               keep_as_parts = false);
    // Cuts along a line drawn in the cut plane, straight through the object along the plane normal. The line is in the
    // coordinates of the plane, and its ends run on straight out of the object. The upper part is on the left of the
    // line, the gap is taken from the lower part.
    // Returns no objects if the line crosses itself or misses the object, or if a mesh is not a closed solid.
    const ModelObjectPtrs& perform_with_line(const Polyline& line, double gap);

    static float calculate_groove_width(const Cut::Groove& groove, const float m_radius);
    }; // namespace Cut

} // namespace Slic3r

#endif /* slic3r_CutUtils_hpp_ */
