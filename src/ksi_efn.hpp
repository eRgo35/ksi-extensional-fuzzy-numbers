#pragma once

/** Extensional fuzzy numbers — library part of main.cpp.
 *
 * @author Krzysztof Siminski (original code)
 *
 * Modified by Michał Czyż:
 *  2026-06-01  relation() returns crisp equality for zero spread instead of
 *              NaN (triangular_efn, gaussian_efn, expabs_efn); floyd_warshall
 *              uses -1 as "no predecessor" (fixes print_paths crash);
 *              removed debug output from owa() and floyd_warshall();
 *              removed unreachable return in fuzzy_set_triangle::membership.
 *  2026-11-01  split from main.cpp into this header; added public getters
 *              (core, p, p_left, p_right); zero-spread guard extended to
 *              trapezoidal_efn and triangular_asymmetric_efn.
 *
 * Licensed under GPL-3.0, see LICENSE.
 */
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <ios>
#include <iostream>
#include <limits>
#include <map>
#include <ostream>
#include <random>
#include <sstream>
#include <unordered_map>
#include <vector>

#define debug(x) std::cerr << __FILE__ << " (" << __LINE__ << ") " << #x << " : " << (x) << std::endl

///////////////////////////////////////


namespace  ksi 
{
   class tnorm 
   {
      public: 
         virtual ~tnorm() = default;
         virtual double value (const double a, const double b) const = 0;
   };

   class tnorm_product : public tnorm
   {
      public: 
         virtual double value (const double a, const double b) const override 
         {
            return a * b;
         }
   };

   class fuzzy_set
   {
      public :
         virtual ~fuzzy_set() = default;
         virtual double membership (const double x) const = 0;
   };

   class fuzzy_set_triangle : public fuzzy_set
   {
      double _supp_left, _core, _supp_right;
      public :
      fuzzy_set_triangle (const double support_left, const double core, const double support_right) : _supp_left(support_left), _core(core), _supp_right(support_right) {}

      virtual double membership (const double x) const override
      {
         if (x < _supp_left or x > _supp_right)
            return 0.0;
         if (x < _core)
         {
            return (x - _supp_left) / (_core - _supp_left);
         }
         else
         {
            return (_supp_right - x) / (_supp_right - _core);
         }
      }
   };
   //////////////////////////

   std::map<double, double> fuzzy_operation (const fuzzy_set & A, const fuzzy_set & B, const tnorm & t, const auto op, const double mini_x, const double maxi_x, const double step)
   {
      std::map<double, double> result;

      for (double x = mini_x; x <= maxi_x; x += step)
      {
         for (double y = mini_x; y <= maxi_x; y += step)
         {
            double memb = t.value(A.membership(x), B.membership(y));
            double z = op(x, y);
            double prev = result[z];
            // debug(x); debug(y); debug(z); debug(value); debug(prev);
            result[z] = std::max(prev, memb);
         }
      }
      return result;
   }

   /////////////////////////
   template <class T> 
   void print (const T & a)
   {
      std::cout << a << " ";
   }
   template <class T> 
   void print (const std::vector<T> & A)
   {
      std::cout << "[ ";
      for (const auto & a : A)
         print(a);
      std::cout << "]" << std::endl;
   }
   /////////////////////////

   class extensional_fuzzy_number
   { 
      public:
         virtual ~extensional_fuzzy_number() = default;
   };

   class triangular_efn : public extensional_fuzzy_number
   {
      public:
         double core() const { return _core; }
         double p() const { return _p; }
         triangular_efn () : triangular_efn(0.0, 0.0) {} 
         triangular_efn (const double number, const double p) : _core(number), _p(p) {}
         static double relation (const double x, const double core, const double p)
         {
            if (p == 0.0)
               return (x == core) ? 1.0 : 0.0;
            return std::max (0.0, 1 - std::abs(x - core) / p);
         }
         static double equal (const triangular_efn & l, const triangular_efn & r)
         {
            double d = std::abs(l._core - r._core);
            double p = std::max(l._p, r._p); 
            return relation(0.0, d, p);
         }
         static double less (const triangular_efn & l, const triangular_efn & r)
         {
            if (l._core > r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double greater (const triangular_efn & l, const triangular_efn & r)
         {
            if (l._core < r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double less_equal (const triangular_efn & l, const triangular_efn & r)
         {
            if (l._core > r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         static double greater_equal (const triangular_efn & l, const triangular_efn & r)
         {
            if (l._core < r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }

         //////////////////
         static triangular_efn zero () 
         {
            return {0.0, 0.0};
         }
         static triangular_efn infinity () 
         {
            return {std::numeric_limits<double>::infinity(), 0.0};
         }
         //////////////////
         triangular_efn operator * (const double & r) const
         {
            return triangular_efn (this->_core * r, this->_p);
         }
         triangular_efn operator * (const triangular_efn & r) const
         {
            return triangular_efn (this->_core * r._core, std::max(this->_p, r._p));
         }
         triangular_efn operator + (const triangular_efn & r) const
         {
            return triangular_efn (this->_core + r._core, std::max(this->_p, r._p));
         }
         triangular_efn operator - (const triangular_efn & r) const
         {
            return triangular_efn (this->_core - r._core, std::max(this->_p, r._p));
         }
         triangular_efn operator / (const triangular_efn & r) const
         {
            return triangular_efn (this->_core / r._core, std::max(this->_p, r._p));
         }
         friend std::ostream & operator << (std::ostream & sos, const triangular_efn & t)
         {
            return sos << "(" << t._core << ", " << t._p << ")";
         }
         //////////////////
      protected:
         double _core; // core of the number
         double _p; // half of the support

   };

   class trapezoidal_efn : public extensional_fuzzy_number 
   {
      public:
         double core() const { return _core; }
         double p() const { return _p; }
         trapezoidal_efn () : trapezoidal_efn(0.0, 0.0) {} 
         trapezoidal_efn (const double number, const double p = 0) : _core(number), _p(p) {}
         static double relation (const double x, const double core, const double p, const double k)
         {
            if (p == 0.0)
               return (x == core) ? 1.0 : 0.0;
            return std::min (1.0, std::max (0.0, 1 - std::abs(x - core) / p) / (1 - k));
         }
         static double equal (const trapezoidal_efn & l, const trapezoidal_efn & r)
         {
            double d = std::abs(l._core - r._core);
            double p = std::max(l._p, r._p); 
            return relation(0.0, d, p, _k);
         }
         static double less (const trapezoidal_efn & l, const trapezoidal_efn & r)
         {
            if (l._core > r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }

         }
         static double greater (const trapezoidal_efn & l, const trapezoidal_efn & r)
         {
            if (l._core < r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double less_equal (const trapezoidal_efn & l, const trapezoidal_efn & r)
         {
            if (l._core > r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         static double greater_equal (const trapezoidal_efn & l, const trapezoidal_efn & r)
         {
            if (l._core < r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }

         //////////////////
         static trapezoidal_efn zero () 
         {
            return {0.0, 0.0};
         }
         static trapezoidal_efn infinity () 
         {
            return {std::numeric_limits<double>::infinity(), 0.0};
         }
         //////////////////
         trapezoidal_efn operator * (const double & r) const
         {
            return trapezoidal_efn (this->_core * r, this->_p);
         }
         trapezoidal_efn operator * (const trapezoidal_efn & r) const
         {
            return trapezoidal_efn (this->_core * r._core, std::max(this->_p, r._p));
         }
         trapezoidal_efn operator + (const trapezoidal_efn & r) const
         {
            return trapezoidal_efn (this->_core + r._core, std::max(this->_p, r._p));
         }
         trapezoidal_efn operator - (const trapezoidal_efn & r) const
         {
            return trapezoidal_efn (this->_core - r._core, std::max(this->_p, r._p));
         }
         trapezoidal_efn operator / (const trapezoidal_efn & r) const
         {
            return trapezoidal_efn (this->_core / r._core, std::max(this->_p, r._p));
         }
         friend std::ostream & operator << (std::ostream & sos, const trapezoidal_efn & t)
         {
            return sos << "(" << t._core << ", " << t._p << ")";
         }
         //////////////////
      protected:
         double _core; // core of the number
         double _p; // half of the support
         static constexpr double _k = 0.5; // length of core in comparison to the length of the support, 0 <= k < 1 

   };

   class triangular_asymmetric_efn  : public extensional_fuzzy_number
   {
      public:
         double core() const { return _core; }
         double p_left() const { return _p_left; }
         double p_right() const { return _p_right; }
         triangular_asymmetric_efn () : triangular_asymmetric_efn(0.0, 0.0, 0.0) {} 
         triangular_asymmetric_efn (const double number, const double p_left = 0, const double p_right = 0) : _core(number), _p_left(p_left), _p_right(p_right) {}
         static double relation (const double x, const double core, const double p_left, const double p_right)
         {
            const double p = (x < core) ? p_left : p_right;
            if (p == 0.0)
               return (x == core) ? 1.0 : 0.0;
            return std::max (0.0, 1 - std::abs(x - core) / p);
         }
         static double equal (const triangular_asymmetric_efn & l, const triangular_asymmetric_efn & r)
         {
            double d = std::abs(l._core - r._core);
            double p_left = std::max(l._p_left, r._p_left); 
            double p_right = std::max(l._p_right, r._p_right); 
            return relation(0.0, d, p_left, p_right);
         }
         static double less (const triangular_asymmetric_efn & l, const triangular_asymmetric_efn & r)
         {
            if (l._core > r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double greater (const triangular_asymmetric_efn & l, const triangular_asymmetric_efn & r)
         {
            if (l._core < r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double less_equal (const triangular_asymmetric_efn & l, const triangular_asymmetric_efn & r)
         {
            if (l._core > r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         static double greater_equal (const triangular_asymmetric_efn & l, const triangular_asymmetric_efn & r)
         {
            if (l._core < r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         //////////////////
         static triangular_asymmetric_efn zero () 
         {
            return {0.0, 0.0, 0.0};
         }
         static triangular_asymmetric_efn infinity () 
         {
            return {std::numeric_limits<double>::infinity(), 0.0, 0.0};
         }
         //////////////////
         triangular_asymmetric_efn operator * (const double & r) const
         {
            return triangular_asymmetric_efn (this->_core * r, this->_p_left, this->_p_right);
         }
         triangular_asymmetric_efn operator * (const triangular_asymmetric_efn & r) const
         {
            return triangular_asymmetric_efn (this->_core * r._core, std::max(this->_p_left, r._p_left), std::max(this->_p_right, r._p_right));
         }
         triangular_asymmetric_efn operator + (const triangular_asymmetric_efn & r) const
         {
            return triangular_asymmetric_efn (this->_core + r._core, std::max(this->_p_left, r._p_left), std::max(this->_p_right, r._p_right));
         }
         triangular_asymmetric_efn operator - (const triangular_asymmetric_efn & r) const
         {
            return triangular_asymmetric_efn (this->_core - r._core, std::max(this->_p_left, r._p_left), std::max(this->_p_right, r._p_right));
         }
         triangular_asymmetric_efn operator / (const triangular_asymmetric_efn & r) const
         {
            return triangular_asymmetric_efn (this->_core / r._core, std::max(this->_p_left, r._p_left), std::max(this->_p_right, r._p_right));
         }
         friend std::ostream & operator << (std::ostream & sos, const triangular_asymmetric_efn & t)
         {
            return sos << "(" << t._core << ", " << t._p_left << ", " << t._p_right << ")";
         }
         //////////////////
      protected:
         double _core; // core of the number
         double _p_left, _p_right; // left and right parts of the support (with regard to the core)

   };

   class gaussian_efn  : public extensional_fuzzy_number
   {
      public:
         double core() const { return _core; }
         double p() const { return _p; }
         gaussian_efn () : gaussian_efn(0.0, 0.0) {} 
         gaussian_efn (const double number, const double p = 0) : _core(number), _p(p) {}; 
         static double relation (const double x, const double core, const double p)
         {
            if (p == 0.0)
               return (x == core) ? 1.0 : 0.0;
            double x_core_2 = (x - core) * (x - core);
            double _2_s_2   = 2 * p * p;
            return std::exp (- x_core_2/ _2_s_2);
         }
         static double equal (const gaussian_efn & l, const gaussian_efn & r)
         {
            double d = std::abs(l._core - r._core);
            double p = std::max(l._p, r._p); 
            return relation(0.0, d, p);
         }
         static double less (const gaussian_efn & l, const gaussian_efn & r)
         {
            if (l._core > r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double greater (const gaussian_efn & l, const gaussian_efn & r)
         {
            if (l._core < r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double less_equal (const gaussian_efn & l, const gaussian_efn & r)
         {
            if (l._core > r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         static double greater_equal (const gaussian_efn & l, const gaussian_efn & r)
         {
            if (l._core < r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         //////////////////
         static gaussian_efn zero () 
         {
            return {0.0, 0.0};
         }
         static gaussian_efn infinity () 
         {
            return {std::numeric_limits<double>::infinity(), 0.0};
         }
         //////////////////
         gaussian_efn operator * (const double & r) const 
         {
            return gaussian_efn (this->_core * r, this->_p);
         }
         gaussian_efn operator * (const gaussian_efn & r) const 
         {
            return gaussian_efn (this->_core * r._core, std::max(this->_p, r._p));
         }
         gaussian_efn operator + (const gaussian_efn & r) const 
         {
            return gaussian_efn (this->_core + r._core, std::max(this->_p, r._p));
         }
         gaussian_efn operator - (const gaussian_efn & r) const 
         {
            return gaussian_efn (this->_core - r._core, std::max(this->_p, r._p));
         }
         gaussian_efn operator / (const gaussian_efn & r) const 
         {
            return gaussian_efn (this->_core / r._core, std::max(this->_p, r._p));
         }
         //////////////////
         friend std::ostream & operator << (std::ostream & sos, const gaussian_efn & t)
         {
            return sos << "(" << t._core << ", " << t._p << ")";
         }
      protected:
         double _core; // core of the number
         double _p; // half of the support

   };

   class expabs_efn  : public extensional_fuzzy_number
   {
      public:
         double core() const { return _core; }
         double p() const { return _p; }
         expabs_efn () : expabs_efn(0.0, 0.0) {} 
         expabs_efn (const double number, const double p = 0) : _core(number), _p(p) {}; 
         static double relation (const double x, const double core, const double p)
         {
            if (p == 0.0)
               return (x == core) ? 1.0 : 0.0;
            double abs_x_core = std::abs(x - core);
            return std::exp (- abs_x_core/ p);
         }
         static double equal (const expabs_efn & l, const expabs_efn & r)
         {
            double d = std::abs(l._core - r._core);
            double p = std::max(l._p, r._p); 
            return relation(0.0, d, p);
         }
         static double less (const expabs_efn & l, const expabs_efn & r)
         {
            if (l._core > r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double greater (const expabs_efn & l, const expabs_efn & r)
         {
            if (l._core < r._core)
               return 0.0;
            else 
            {
               return 1 - equal (l, r);
            }
         }
         static double less_equal (const expabs_efn & l, const expabs_efn & r)
         {
            if (l._core > r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         static double greater_equal (const expabs_efn & l, const expabs_efn & r)
         {
            if (l._core < r._core)
               return equal(l, r);
            else 
            {
               return 1;
            }
         }
         //////////////////
         static expabs_efn zero () 
         {
            return {0.0, 0.0};
         }
         static expabs_efn infinity () 
         {
            return {std::numeric_limits<double>::infinity(), 0.0};
         }
         //////////////////
         expabs_efn operator * (const double & r) const 
         {
            return expabs_efn (this->_core * r, this->_p);
         }
         expabs_efn operator * (const expabs_efn & r) const 
         {
            return expabs_efn (this->_core * r._core, std::max(this->_p, r._p));
         }
         expabs_efn operator + (const expabs_efn & r) const 
         {
            return expabs_efn (this->_core + r._core, std::max(this->_p, r._p));
         }
         expabs_efn operator - (const expabs_efn & r) const 
         {
            return expabs_efn (this->_core - r._core, std::max(this->_p, r._p));
         }
         expabs_efn operator / (const expabs_efn & r) const 
         {
            return expabs_efn (this->_core / r._core, std::max(this->_p, r._p));
         }
         //////////////////
         friend std::ostream & operator << (std::ostream & sos, const expabs_efn & t)
         {
            return sos << "(" << t._core << ", " << t._p << ")";
         }
      protected:
         double _core; // core of the number
         double _p; // parameter

   };
}

namespace ksi 
{
   template <class T>
      void sort(typename std::vector<T> & numbers)
      {
         std::size_t size = numbers.size();
         for (std::size_t i = 1; i < size; i++)
         {
            T minimum = numbers[i];
            std::size_t j = i;
            while (j > 0 and minimum < numbers[j - 1]) 
            {
               numbers[j] = numbers[j - 1];
               j--;
            }
            numbers[j] = minimum;
         }
      }

   template <class T>
      void sort(typename std::vector<T> & numbers, const double xi)
      {
         std::size_t size = numbers.size();
         for (std::size_t i = 1; i < size; i++)
         {
            T minimum = numbers[i];
            std::size_t j = i;

            while (j > 0 and T::less(minimum, numbers[j - 1]) > xi) 
            {
               numbers[j] = numbers[j - 1];
               j--;
            }
            numbers[j] = minimum;
         }
      }

   template <typename T>
      T owa (const typename std::vector<T> & values, const std::vector<double> & weights)
      {
         if (values.size() != weights.size())
         {
            std::stringstream sos;
            sos << "Number of values (" << values.size() << ") does not match number of weights (" << weights.size() << ").";
            throw sos.str(); 
         }

         typename std::vector<T> X (values);
         ksi::sort(X);
         T results;
         for (std::size_t i = 0; i < values.size(); ++i)
         {
            results = results + X[i] * weights[i];
         }
         return results;
      }

   template <typename T>
      T owa (const typename std::vector<T> & values, const std::vector<double> & weights, const double xi)
      {
         if (values.size() != weights.size())
         {
            std::stringstream sos;
            sos << "Number of values (" << values.size() << ") does not match number of weights (" << weights.size() << ").";
            throw sos.str(); 
         }

         typename std::vector<T> X (values);
         ksi::sort(X, xi);
         T result;
         for (std::size_t i = 0; i < values.size(); ++i)
         {
            result = result + X[i] * weights[i];
         }
         return result;
      }

   template <typename T>
      class graph
      {
         public: 
            std::unordered_map<int, std::vector<std::pair<int, T>>> nodes;

         public:
            void add_edge (const int start_node, const int end_node, const T &  weight)
            {
               nodes[start_node].push_back({end_node,  weight});

               if (nodes.count(end_node) == 0)
                  nodes.insert({end_node, {}});
            }
         public:
            template <typename Y>
               friend std::ostream & operator << (std::ostream &, const graph<Y> &);
      };

   template <typename T>
      std::ostream & operator << (std::ostream & sos, const graph<T> & g)
      {
         for (const auto & n : g.nodes)
         {
            for (const auto & e : n.second)
            {
               sos << n.first << " -> " << e.first << " : " << e.second << std::endl;
            }
         }
         return sos;
      }

   template <typename T>
      void print (std::ostream & sos, const std::unordered_map<int, std::unordered_map<int, T>> & d) 
      {
         for (const auto [i, edges] : d)
         {
            sos << i << " | ";
            for (const auto [j, w] : edges)
            {
               sos << w << " ";             
            }
            sos << std::endl;
         }
      }

   template <typename T>
      void print_paths (std::ostream & sos, const std::unordered_map<int, std::unordered_map<int, T>> & d, const std::unordered_map<int, std::unordered_map<int, int>> & p)
      {
         // najpierw sczytuje indeksy wezlow:
         std::vector<int> node_indices;
         for (const auto [index, _] : d)
            node_indices.push_back(index);

         // wypisuje sciezki:
         for (const int i : node_indices)
         {
            for (const int j : node_indices)
            {
               if (i != j) 
               {
                  sos << "d[" << i <<  "][" << j << "]: " << d.at(i).at(j) << ", p: ";
                  sos << i;
                  int predecessor = p.at(i).at(j);
                  auto prev = i;
                  while (predecessor != prev and predecessor != j and predecessor != -1)
                  {
                     auto distance = d.at(prev).at(predecessor);
                     // sos << " ---[" << distance << "]--> " << predecessor;
                     sos << " ---" << distance << "--> " << predecessor;
                     prev = predecessor;
                     predecessor = p.at(predecessor).at(j);
                  }
                  auto distance =  d.at(prev).at(j);
                  sos << " ---[" << distance << "]--> " << j << std::endl;
               }
            }
         }
      }

   template <typename T>
      std::pair< std::unordered_map<int, std::unordered_map<int, T>>, std::unordered_map<int, std::unordered_map<int, int>>>
      floyd_warshall (const graph<T> & G, const double xi)
      {
         std::vector<int> node_indices;
         for (const auto n : G.nodes)
         {
            node_indices.push_back(n.first); 
         }
         // Mam indeksy wszystkich wierzcholkow.
         std::unordered_map<int, std::unordered_map<int, T>> d; // distances 
         std::unordered_map<int, std::unordered_map<int, int>> p; // predecessors 

         // inicjalizacja macierzy p i d:

         for (const int i : node_indices)
         {
            for (const int j : node_indices)
            {
               if  (i == j)
               {
                  d[i][j] = T::zero();  
                  p[i][j] = j;
               }
               else 
               {
                  d[i][j] = T::infinity();
                  p[i][j] = -1; // nothing (no predecessor)
               }
            }
         }
         for (const auto [i, edges] : G.nodes)
         {
            for (const auto [j, w] : edges)
            {
               d[i][j] = w;
               p[i][j] = j;
            }
         }

         // no to jestemy gotowi!
         {
            for (const int k : node_indices)
            {
               for (const int i : node_indices)
               {
                  for (const int j : node_indices)
                  {
                     T suma = d[i][k] + d[k][j];
                     if (T::less(suma, d[i][j]) > xi)
                     {
                        d[i][j] = suma;
                        p[i][j] = p[i][k];
                     }
                  }
               }
            }
         }
         return {d, p};
      }
}

namespace ksi 
{
   template <typename T>
   class linear_regression
   {
      std::vector<std::vector<T>> transpose (const std::vector<std::vector<T>> & matrix)
      {
         auto num_rows = matrix.size();
         auto num_cols = matrix[0].size(); 

         std::vector<std::vector<T>> transposed (num_cols, std::vector<T>(num_rows));
         for (std::size_t i = 0; i < num_rows; ++i)
         {
            for (std::size_t j = 0; j < num_cols; ++j)
            {
               transposed[j][i] = matrix[i][j];
            }
         }
         return transposed;
      }

      std::vector<std::vector<T>> multiply (const std::vector<std::vector<T>> & A, const std::vector<std::vector<T>> & B)
      {
         auto num_rows_A = A.size();
         auto num_cols_A = A[0].size();
         auto num_rows_B = B.size();
         auto num_cols_B = B[0].size();

         if (num_cols_A != num_rows_B)
         {
            throw "Number of columns in A must match number of rows in B.";
         }

         std::vector<std::vector<T>> result (num_rows_A, std::vector<T>(num_cols_B, T()));
         for (std::size_t i = 0; i < num_rows_A; ++i)
         {
            for (std::size_t j = 0; j < num_cols_B; ++j)
            {
               for (std::size_t k = 0; k < num_cols_A; ++k)
               {
                  result[i][j] = result[i][j] + A[i][k] * B[k][j];
               }
            }
         }
         return result;
      }

      std::vector<std::vector<T>> invert (const std::vector<std::vector<T>> & matrix)
      {
         // inversja macierzy, np. metodą Gaussa-Jordana 
         // metoda Gaussa-Jordana: 
         
         auto num_rows = matrix.size();
         auto extented_matrix = matrix; // rozszerzona macierz [A | I]
         for (std::size_t i = 0; i < num_rows; ++i)
         {
            extented_matrix[i].resize(2 * num_rows, T());
            extented_matrix[i][num_rows + i] = T() + T(1); // dodajemy macierz jednostkową
         }
         // etap drugi: redukcja do postaci schodkowej 
         for (std::size_t i = 0; i < num_rows; ++i)
         {
            // eliminacja Gaussa
            for (std::size_t j = i + 1; j < num_rows; ++j)
            {
               T factor = extented_matrix[j][i] / extented_matrix[i][i];
               for (std::size_t k = i; k < 2 * num_rows; ++k)
               {
                  extented_matrix[j][k] = extented_matrix[j][k] - factor * extented_matrix[i][k];
               }
            }
         }
         // etap trzeci: redukcja do postaci diagonalnej  
         for (std::size_t i = num_rows; i > 0; --i)
         {
            // eliminacja Gaussa-Jordana
            for (std::size_t j = i - 1; j > 0; --j)
            {
               T factor = extented_matrix[j - 1][i - 1] / extented_matrix[i - 1][i - 1];
               for (std::size_t k = i - 1; k < 2 * num_rows; ++k)
               {
                  extented_matrix[j - 1][k] = extented_matrix[j - 1][k] - factor * extented_matrix[i - 1][k];
               }
            }
         }

         // etap czwarty: normalizacja do postaci jednostkowej
         for (std::size_t i = 0; i < num_rows; ++i)
         {
            T factor = extented_matrix[i][i];
            for (std::size_t k = i; k < 2 * num_rows; ++k)
            {
               extented_matrix[i][k] = extented_matrix[i][k] / factor;
            }
         }
         
         // etap piąty: wyodrębnienie macierzy odwrotnej 

         for (std::size_t i = 0; i < num_rows; ++i)
         {
            for (std::size_t j = 0; j < num_rows; ++j)
            {
               extented_matrix[i][j] = extented_matrix[i][num_rows + j];
            }
            extented_matrix[i].resize(num_rows);
         }

         return extented_matrix; 
      }


      public: 
         std::vector<std::vector<T>> elaborate_coefficients (const std::vector<std::vector<T>> & points, const std::vector<std::vector<T>> & output)
         {
            // points: matrix of input points, 
            // output: vector of output values
            // maths formula : points * coefficients = output 
            //
            std::vector<T> coefficients;
            // maths: coefficients = (points^T * points)^(-1) * points^T * output  
            auto pointsT = transpose(points);
            auto pointsT_points = multiply(pointsT, points);
            auto pointsT_points_inv = invert(pointsT_points);
            auto pointsT_output = multiply(pointsT, output);

            return multiply(pointsT_points_inv, pointsT_output);
         }

   };
}

