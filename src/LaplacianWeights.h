#ifndef LAPLACIANWEIGHTS_H
#define LAPLACIANWEIGHTS_H

#include <vector>
#include <map>
#include "Mesh.h"



//-------------------------------------------------------------------------------------//
//-------------------------------------------------------------------------------------//
//
// This class describes the implementation of the well known cotangent weights
// Here, weight( v1 , v2 ) is half the sum of the cotangent angles of the opposite corners in the triangles (v1,v2,other)
//   Careful ! these weights can be negative !
//
// Additionally, we provide a scheme for non-symmetric (!!!) POSITIVE edge weights
//   Careful ! these weights are non-symetric ! e_ij != e_ji
//
//-------------------------------------------------------------------------------------//
//-------------------------------------------------------------------------------------//





// access to an edge is of complexity O( log(val) ), with val the average valence of the vertices

//---------------------------------   YOU DO NOT NEED TO CHANGE THE FOLLOWING CODE  --------------------------------//
class LaplacianWeights{
private:
    unsigned int n_vertices;
    std::vector< std::map< unsigned int , double > > edge_weights;
    std::vector< double > vertex_weights;

public:
    LaplacianWeights() : n_vertices(0) {}
    void clear()
    {
        n_vertices = 0;
        edge_weights.clear();
        vertex_weights.clear();
    }
    ~LaplacianWeights() { clear(); }

    double sumVertexWeights() const {
        double s = 0.0;
        for(unsigned int v = 0 ; v < n_vertices ; ++v) {
            s += vertex_weights[v];
        }
        return s;
    }

    void resize( unsigned int nVertices )
    {
        clear();
        if( nVertices > 0 )
        {
            n_vertices = nVertices;
            edge_weights.resize(nVertices);
            vertex_weights.resize(nVertices , 0.0);

            for( unsigned int v = 0 ; v < nVertices ; ++v )
            {
                edge_weights[v].clear();
                vertex_weights[v] = 0.0;
            }
        }
    }
    unsigned int get_n_adjacent_edges( unsigned int vertex_index ) const
    {
        return edge_weights[vertex_index].size();
    }
    double get_edge_weight( unsigned int v1 , unsigned int v2 ) const
    {
        std::map< unsigned int , double >::const_iterator it = edge_weights[v1].find(v2);
        if( it == edge_weights[v1].end() ) return 0.0;
        return it->second;
    }
    unsigned int get_n_vertices() const
    {
        return n_vertices;
    }


    std::map< unsigned int , double >::iterator get_weight_of_adjacent_edges_it_begin( unsigned int v1 )
    {
        return edge_weights[v1].begin();
    }
    std::map< unsigned int , double >::iterator get_weight_of_adjacent_edges_it_end( unsigned int v1 )
    {
        return edge_weights[v1].end();
    }

    std::map< unsigned int , double >::const_iterator get_weight_of_adjacent_edges_it_begin( unsigned int v1 ) const
    {
        return edge_weights[v1].begin();
    }
    std::map< unsigned int , double >::const_iterator get_weight_of_adjacent_edges_it_end( unsigned int v1 ) const
    {
        return edge_weights[v1].end();
    }

    double get_vertex_weight( unsigned int v ) const
    {
        return vertex_weights[v];
    }

    //-----------------------------------------------------------------------------------//
    //-----------------------------------------------------------------------------------//
    //-----------------------------------------------------------------------------------//
    //---------------------------------  CODE TO CHANGE  --------------------------------//
    //-----------------------------------------------------------------------------------//
    //-----------------------------------------------------------------------------------//
    //-----------------------------------------------------------------------------------//

    //--------------------------   Cotangent weights:   ------------------------//
    // Weight of edge eij : i<->j is the sum of cotangent of opposite angles divided by 2
    // wij = 1/2 * (cot(alpha_ij) + cot(beta_ij)) alpha_ij and beta_ij being the two opposite angles of the edge ij
    
    void buildCotangentWeightsOfTriangleMesh( const Mesh& mesh)
    {
        resize(mesh.V.size());

        // For each triangle, compute cotangents at each corner and add to opposite edges
        for (unsigned int t = 0; t < mesh.T.size(); ++t) {
            unsigned int i0 = mesh.T[t][0];
            unsigned int i1 = mesh.T[t][1];
            unsigned int i2 = mesh.T[t][2];

            Vec3 p0 = mesh.V[i0].p;
            Vec3 p1 = mesh.V[i1].p;
            Vec3 p2 = mesh.V[i2].p;

            // compute cotangent at p0 (angle between p1-p0 and p2-p0)
            Vec3 u0 = p1 - p0;
            Vec3 v0 = p2 - p0;
            double denom0 = Vec3::cross(u0, v0).length();
            double cot0 = 0.0;
            if (denom0 > 1e-12) cot0 = Vec3::dot(u0, v0) / denom0;

            // cotangent at p1
            Vec3 u1 = p2 - p1;
            Vec3 v1 = p0 - p1;
            double denom1 = Vec3::cross(u1, v1).length();
            double cot1 = 0.0;
            if (denom1 > 1e-12) cot1 = Vec3::dot(u1, v1) / denom1;

            // cotangent at p2
            Vec3 u2 = p0 - p2;
            Vec3 v2 = p1 - p2;
            double denom2 = Vec3::cross(u2, v2).length();
            double cot2 = 0.0;
            if (denom2 > 1e-12) cot2 = Vec3::dot(u2, v2) / denom2;

            // opposite edges receive the cotangent of the opposite corner
            // edge (i1,i2) opposite i0
            edge_weights[i1][i2] += cot0;
            edge_weights[i2][i1] += cot0;

            // edge (i2,i0) opposite i1
            edge_weights[i2][i0] += cot1;
            edge_weights[i0][i2] += cot1;

            // edge (i0,i1) opposite i2
            edge_weights[i0][i1] += cot2;
            edge_weights[i1][i0] += cot2;

            // accumulate barycentric area for vertex weights
            double area = Vec3::cross(p1 - p0, p2 - p0).length() * 0.5;
            vertex_weights[i0] += area / 3.0;
            vertex_weights[i1] += area / 3.0;
            vertex_weights[i2] += area / 3.0;
        }

        // final factor 1/2 for cotangent weights
        for (unsigned int v = 0; v < n_vertices; ++v) {
            for (std::map< unsigned int , double >::iterator it = edge_weights[v].begin(); it != edge_weights[v].end(); ++it) {
                it->second *= 0.5;
            }
        }
    }

    //---------------------------------   YOU DO NOT NEED TO CHANGE THE FOLLOWING CODE  --------------------------------//

    //------------------------------------   Barycentric weights:  --------------------------------//
    // Weight of vertex i is its barycentric area (sum of areas of connected triangles divided by 3)
    // Weight of directed edge i->j is its barycentric area divided by the weight of vertex i
    // CAREFUL: weight(i->j) is different from weight(j->i) !
    //          EDGE WEIGHTS ARE NOT SYMMETRIC !
    // These weights are all positive

    template< class vertex_t , class triangle_t >
    void buildBarycentricWeightsOfTriangleMesh( const std::vector< vertex_t > & vertices , const std::vector< triangle_t > & triangles )
    {
        resize(vertices.size());

        for( unsigned int t = 0 ; t < triangles.size() ; ++t )
        {
            unsigned int v0 = triangles[t][0];
            unsigned int v1 = triangles[t][1];
            unsigned int v2 = triangles[t][2];

            Vec3 p0( vertices[v0][0] , vertices[v0][1] , vertices[v0][2] );
            Vec3 p1( vertices[v1][0] , vertices[v1][1] , vertices[v1][2] );
            Vec3 p2( vertices[v2][0] , vertices[v2][1] , vertices[v2][2] );

            double t_area_by_3 = Vec3::cross( p1 - p0 , p2 - p0 ).norm() / 6.0;

            // Barycentric weights:
            edge_weights[v1][v2] += t_area_by_3;
            edge_weights[v2][v1] += t_area_by_3;

            edge_weights[v0][v2] += t_area_by_3;
            edge_weights[v2][v0] += t_area_by_3;

            edge_weights[v1][v0] += t_area_by_3;
            edge_weights[v0][v1] += t_area_by_3;

            vertex_weights[v0] += t_area_by_3;
            vertex_weights[v1] += t_area_by_3;
            vertex_weights[v2] += t_area_by_3;
        }
        for( unsigned int v = 0 ; v < n_vertices ; ++v )
        {
            double v_area = vertex_weights[v];
            for( std::map< unsigned int , double >::iterator it = edge_weights[v].begin() ; it != edge_weights[v].end() ; ++it )
            {
                // todo:: make sure it does not mess up the iterator (it should not, they are supposed to be ordered solely based on it->first, but, not sure)
                edge_weights[v][it->first] = it->second / v_area;
            }
        }
    }

};





#endif // LAPLACIANWEIGHTS_H
