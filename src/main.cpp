#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include "obj_reader.h"
#include <glm/gtx/hash.hpp>
#include <unordered_map>
#include <vector>
#include <chrono>

// On sort ces variables du main pour les utiliser dans simplifyMesh() 
int R = 10; // résolution
std::vector<glm::vec3> vertices;
std::vector<std::vector<int>> faces;
glm::vec3 B_min, B_max;
float maxDim = 1.0f;
polyscope::SurfaceMesh* mesh = nullptr;
double tempsSimplification = 0;
bool QEM = false; 


// EXERCICE 2
void computeBoundingBox(const std::vector<glm::vec3>& points, glm::vec3& bmin, glm::vec3& bmax){
    bmin = points[0];
    bmax = points[0];
    for(const auto vertex : points){
        if(vertex[0] < bmin[0]) bmin[0] = vertex[0];
        if(vertex[0] > bmax[0]) bmax[0] = vertex[0];
        if(vertex[1] < bmin[1]) bmin[1] = vertex[1];
        if(vertex[1] > bmax[1]) bmax[1] = vertex[1];
        if(vertex[2] < bmin[2]) bmin[2] = vertex[2];
        if(vertex[2] > bmax[2]) bmax[2] = vertex[2];
    }
}

// TOUJOURS EXERCICE 2
glm::ivec3 getGridCoordinates(const glm::vec3& p, const glm::vec3& bmin, float cellSize){
    glm::vec3 g = (p - bmin) / cellSize;
    glm::ivec3 res = glm::trunc(g);
    return res;
}

void simplifyMesh(){
    auto start = std::chrono::steady_clock::now();
    float h = maxDim / R;
    std::vector<int> vertexCluster;
    vertexCluster.reserve(vertices.size());
    std::unordered_map<glm::ivec3, int> vertexClusterMap;
    for(const auto& vertex : vertices){
        glm::ivec3 gi = getGridCoordinates(vertex, B_min, h);
        if(!vertexClusterMap.contains(gi)){
            int maxid = vertexClusterMap.size();
            vertexClusterMap[gi] = maxid;
        }
        vertexCluster.push_back(vertexClusterMap.at(gi));
    }
    mesh->addVertexScalarQuantity("EX 3 : Visualisation ID groupe", vertexCluster);

    // EXERCICE 4
    std::vector<glm::vec3> simplifiedPoints;
    simplifiedPoints.resize(vertexClusterMap.size());
    int size = vertices.size();

    for(auto& b : simplifiedPoints){
        b = {0., 0., 0.};
    }

    if(QEM){
        std::vector<glm::mat4> quadrics(vertexClusterMap.size(), glm::mat4(0.0f));
        for (const auto& face : faces){
            const glm::vec3& v0 = vertices[face[0]];
            const glm::vec3& v1 = vertices[face[1]];
            const glm::vec3& v2 = vertices[face[2]];

            glm::vec3 n = glm::cross(v1 - v0, v2 - v0);
            float len = glm::length(n);
            if (len < 1e-8f) continue; // ignore un triangle d'entrée d'aire nulle
            n /= len;

            float d = -glm::dot(n, v0);
            glm::vec4 q(n, d);

            // Q_q = q * q^T
            glm::mat4 Q_face = glm::outerProduct(q, q);

            // Ajout aux cellules des 3 sommets
            int c0 = vertexCluster[face[0]];
            int c1 = vertexCluster[face[1]];
            int c2 = vertexCluster[face[2]];

            quadrics[c0] += Q_face;
            if (c1 != c0) quadrics[c1] += Q_face;
            if (c2 != c0 && c2 != c1) quadrics[c2] += Q_face;
        }

        // x* = -B^(-1) * w
        for (int i = 0; i < vertexClusterMap.size(); i++) {
            glm::mat3 B(quadrics[i]);
            glm::vec3 w(quadrics[i][3]);

            simplifiedPoints[i] = -glm::inverse(B) * w;
        }
    } else{ // version barycentre
        for(int i = 0; i<size; i++){
            glm::ivec3 coord = getGridCoordinates(vertices[i], B_min, h);
            simplifiedPoints[vertexClusterMap.at(coord)] += vertices[i];
        }

        for(const auto v : vertexClusterMap){
            int n = std::count(vertexCluster.begin(), vertexCluster.end(), v.second);
            simplifiedPoints[v.second] /= n;
        }
    }    

    // EXERCICE 5 : Faces

    std::vector<std::vector<int>> simplifiedFaces;
    std::set<std::vector<int>> tabFacesVues;
    simplifiedFaces.reserve(faces.size());

    for(const auto& face : faces){
        int v0 = vertexCluster[face[0]];
        int v1 = vertexCluster[face[1]];
        int v2 = vertexCluster[face[2]];

        if(v0 == v1 || v1 == v2 || v2 == v0){
            continue; // le triangle est degénéré, on l'ajoute pas
        }

        std::vector<int> sortedFace = {v0, v1, v2};
        std::sort(sortedFace.begin(), sortedFace.end());

        if(tabFacesVues.contains(sortedFace)){
            continue; // le triangle est un doublon, on l'ajoute pas
        }

        tabFacesVues.insert(sortedFace);
        simplifiedFaces.push_back({v0, v1, v2});
    }

    auto simplifiedMesh = polyscope::registerSurfaceMesh("simplified mesh", simplifiedPoints, simplifiedFaces);
    simplifiedMesh->resetTransform();

    auto end = std::chrono::steady_clock::now();
    tempsSimplification = std::chrono::duration<double, std::milli>(end - start).count();
}

void callback(){
    ImGui::PushItemWidth(100);
    ImGuiIO &io = ImGui::GetIO();
    ImGui::SliderInt("Resolution", &R, 5, 128);
    ImGui::Checkbox("Version QEM (sinon barycentre)", &QEM);
    if (ImGui::Button("Simplifier")){
        simplifyMesh();
    }
    ImGui::Text("Temps de simplification : %0.4f ms", tempsSimplification);
}

int main(int argc, char **argv) {

    // Options
    polyscope::options::autocenterStructures = true;
    polyscope::view::windowWidth = 1024;
    polyscope::view::windowHeight = 1024;

    // Initialize polyscope - EXERCICE 1
    polyscope::init();

    readOBJ("../data/mesh/lucy.obj", vertices, faces);
    mesh = polyscope::registerSurfaceMesh("input mesh", vertices, faces);
    mesh->resetTransform();

    computeBoundingBox(vertices, B_min, B_max);

    float dim_x = B_max[0] - B_min[0];
    float dim_y = B_max[1] - B_min[1];
    float dim_z = B_max[2] - B_min[2];

    maxDim = glm::max(dim_x, dim_y, dim_z);

    simplifyMesh();
    

    // Add the callback
    polyscope::state::userCallback = callback;

    // Show the gui
    polyscope::show();

    return 0;
}
