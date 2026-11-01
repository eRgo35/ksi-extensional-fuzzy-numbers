
/** This is the implementation of several types of extensional fuzzy numbers with application examples 
 *
 * @author Krzysztof Siminski
 * @date   2024-09-06
 * @date   2026-07-30
 *
 * CITATION REQUEST:
 * Please cite this if you use this code:
 * 
 *
 *
 *
 * */

#include "ksi_efn.hpp"
//---------------------
void example_1()
{
  {
         std::cout << "# example 1" << std::endl; 

         // Floyd-Warshall algorithm 
         ksi::graph<ksi::triangular_asymmetric_efn> G; // graph 

         /////////////////
         G.add_edge(	 1, 2, {820,20,20 });
         G.add_edge(	 1, 3, {361,11,9 });
         G.add_edge(	 1, 6, {677,27,6 });
         G.add_edge(	 1, 9, {300,10,50 });
         G.add_edge(	 1, 10, {450,30,20 });
         G.add_edge(	 2, 3, {186,6,7 });
         G.add_edge(	 2, 5, {510,15,15 });
         G.add_edge(	 2, 9, {930,30,30 });
         G.add_edge(	 3, 4, {667,17,216 });
         G.add_edge(	 3, 5, {748,18,22 });
         G.add_edge(	 3, 8, {443,18,22 });
         G.add_edge(	 4, 5, {199,9,11 });
         G.add_edge(	 4, 6, {340,30,20 });
         G.add_edge(	 4, 11, {740,30,30 });
         G.add_edge(	 5, 6, {660,50,30 });
         G.add_edge(	 6, 11, {242,12,18 });
         G.add_edge(	 7, 6, {410,20,30 });
         G.add_edge(	 7, 11, {472,22,18 });
         G.add_edge(	 8, 4, {730,20,5 });
         G.add_edge(	 8, 7, {242,12,13 });
         G.add_edge(	 9, 8, {137,7,8 });
         G.add_edge(	 9, 7, {130,10,20 });
         G.add_edge(	 9, 10, {242,12,18 });
         G.add_edge(	 10, 7, {342,12,8 });
         G.add_edge(	 10, 11, {1310, 60, 130});
         /////////////////

         std::cout << "graph:" << std::endl;
         std::cout << G << std::endl;

         const double xi {0.3};
         auto [d, p] = ksi::floyd_warshall(G, xi);
         std::cout << "xi: " << xi << std::endl;
         std::cout << "distance matrix" << std::endl;
         ksi::print (std::cout, d);
         std::cout << "predecessor matrix" << std::endl;
         ksi::print (std::cout, p);
         std::cout  << "paths" << std::endl;
         print_paths(std::cout, d, p);
         std::cout << std::endl;
         std::cout << "----------------------" << std::endl;
         std::cout << std::endl;

      } 
}
void example_2()
{
  {
         std::cout << "# example 2" << std::endl; 

         // Floyd-Warshall algorithm 
         ksi::graph<ksi::triangular_asymmetric_efn> G; // graph 
         G.add_edge(1, 2, { 2, 1, 1});
         G.add_edge(1, 3, { 7, 2, 2});
         G.add_edge(2, 3, { 4, 3, 5});
         G.add_edge(2, 4, { 11, 1, 1});
         G.add_edge(2, 5, { 6, 1, 1});
         G.add_edge(3, 4, { 9, 1, 1});
         G.add_edge(4, 5, { -8, 1, 1});
         G.add_edge(4, 6, { 13, 2, 1});
         G.add_edge(5, 6, { 9, 1, 1});

         std::cout << "graph:" << std::endl;
         std::cout << G << std::endl;

         const double xi {0.3};
         auto [d, p] = ksi::floyd_warshall(G, xi);
         std::cout << "xi: " << xi << std::endl;
         std::cout << "distance matrix" << std::endl;
         ksi::print (std::cout, d);
         std::cout << "predecessor matrix" << std::endl;
         ksi::print (std::cout, p);
         std::cout  << "paths" << std::endl;
         print_paths(std::cout, d, p);
         std::cout << std::endl;
         std::cout << "----------------------" << std::endl;
         std::cout << std::endl;

      } 
}
//---------------------
void fuzzy_operations()
{
   ksi::fuzzy_set_triangle A (2, 3, 5);
   ksi::fuzzy_set_triangle B (6, 7, 9);
   ksi::tnorm_product t;
   

   {
      std::cout << "------------------------------" << std::endl; 
      auto product = [](auto a, auto b){return a * b;};

      auto C = fuzzy_operation(A, B, t, product, 1.0, 10.0, 0.011);

      for (const auto [x, m] : C)
      {
         std::cout << std::fixed << std::setprecision(6) << x << " " << m << std::endl;
      }
      std::cout << "------------------------------" << std::endl; 
   }
   {
      std::cout << "------------------------------" << std::endl; 
      auto suma = [](auto a, auto b){return a + b;};

      auto C = fuzzy_operation(A, B, t, suma, 1.0, 10.0, 0.011);

      for (const auto [x, m] : C)
      {
         std::cout << std::fixed << std::setprecision(6) << x << " " << m << std::endl;
      }
      std::cout << "------------------------------" << std::endl; 
   }
}

void example_comparison ()
{
   {
      {
         std::cout << "gaussian EFN" << std::endl;

         std::vector<double> fuzzifications;
         for (double f = 0; f < 10; f += 1)
            fuzzifications.push_back(f);
         for (double f = 10; f < 50; f += 5)
            fuzzifications.push_back(f);
         for (double f = 50; f < 110; f += 10)
            fuzzifications.push_back(f);

         for (double f : fuzzifications)
         {
            ksi::gaussian_efn _70 { 70, f};
            ksi::gaussian_efn _80 { 80, f};
            std::cout << "" << _70 << " = " << _80 << " : " << ksi::gaussian_efn::equal(_70, _80) << "\t";
            std::cout << "" << _70 << " < " << _80 << " : " << ksi::gaussian_efn::less(_70, _80) << std::endl;
         }
      }
      {
         std::cout << "expabs_efn EFN" << std::endl;

         std::vector<double> fuzzifications;
         for (double f = 0; f < 10; f += 1)
            fuzzifications.push_back(f);
         for (double f = 10; f < 50; f += 5)
            fuzzifications.push_back(f);
         for (double f = 50; f < 110; f += 10)
            fuzzifications.push_back(f);

         for (double f : fuzzifications)
         {
            ksi::expabs_efn _70 { 70, f};
            ksi::expabs_efn _80 { 80, f};
            std::cout << "" << _70 << " = " << _80 << " : " << ksi::expabs_efn::equal(_70, _80) << "\t";
            std::cout << "" << _70 << " < " << _80 << " : " << ksi::expabs_efn::less(_70, _80) << std::endl;
         }
      }
      {
         std::cout << "triangular_efn EFN" << std::endl;

         std::vector<double> fuzzifications;
         for (double f = 0; f < 10; f += 1)
            fuzzifications.push_back(f);
         for (double f = 10; f < 50; f += 5)
            fuzzifications.push_back(f);
         for (double f = 50; f < 110; f += 10)
            fuzzifications.push_back(f);

         for (double f : fuzzifications)
         {
            ksi::triangular_efn _70 { 70, f};
            ksi::triangular_efn _80 { 80, f};
            std::cout << "" << _70 << " = " << _80 << " : " << ksi::triangular_efn::equal(_70, _80) << "\t";
            std::cout << "" << _70 << " < " << _80 << " : " << ksi::triangular_efn::less(_70, _80) << std::endl;
         }
      }
      {
         std::cout << "trapezoidal_efn EFN" << std::endl;

         std::vector<double> fuzzifications;
         for (double f = 0; f < 10; f += 1)
            fuzzifications.push_back(f);
         for (double f = 10; f < 50; f += 5)
            fuzzifications.push_back(f);
         for (double f = 50; f < 110; f += 10)
            fuzzifications.push_back(f);

         for (double f : fuzzifications)
         {
            ksi::trapezoidal_efn _70 { 70, f};
            ksi::trapezoidal_efn _80 { 80, f};
            std::cout << "" << _70 << " = " << _80 << " : " << ksi::trapezoidal_efn::equal(_70, _80) << "\t";
            std::cout << "" << _70 << " < " << _80 << " : " << ksi::trapezoidal_efn::less(_70, _80) << std::endl;
         }
      }
      {
         const int PREC {4};
         const int WID  {8};

         std::vector<double> fuzzifications;
         for (double f = 0; f < 20; f += 1)
            fuzzifications.push_back(f);
         for (double f = 20; f < 50; f += 5)
            fuzzifications.push_back(f);
         for (double f = 50; f < 110; f += 10)
            fuzzifications.push_back(f);

         std::cout << "fuzzification triangular trapezoidal gaussian expabs" << std::endl;
         for (double f : fuzzifications)
         {
            ksi::triangular_efn  t_70 { 70, f};
            ksi::triangular_efn  t_80 { 80, f};
            ksi::trapezoidal_efn r_70 { 70, f};
            ksi::trapezoidal_efn r_80 { 80, f};
            ksi::gaussian_efn    g_70 { 70, f};
            ksi::gaussian_efn    g_80 { 80, f};
            ksi::expabs_efn      e_70 { 70, f};
            ksi::expabs_efn      e_80 { 80, f};


            std::cout << std::setw(WID) << std::setprecision(PREC) << std::fixed << f 
               << "   " << ksi::triangular_efn::equal(t_70, t_80) 
               << "   " << ksi::trapezoidal_efn::equal(r_70, r_80) 
               << "   " << ksi::gaussian_efn::equal(g_70, g_80) 
               << "   " << ksi::expabs_efn::equal(e_70, e_80) 
               << std::endl;
         }
      }

   }

}

void example_sorting()
{
   std::cout << std::endl;
   std::cout << "======================" << std::endl;
   std::cout << "EXAMPLE: SORTING" << std::endl;
   std::cout << "======================" << std::endl;
   std::cout << std::endl;

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "type: int" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<int> A {4, -4, 5, 0, 7,4}; 
      std::cout << "input:" << std::endl;
      ksi::print(A);
      std::cout << "output:" << std::endl;
      ksi::sort(A);
      ksi::print(A);
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "type: double" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<double> A {4.5, -4.3, 5.6, 0.4, 7.7,4.2}; 
      std::cout << "input:" << std::endl;
      ksi::print(A);
      std::cout << "output:" << std::endl;
      ksi::sort(A);
      ksi::print(A);
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "type: ksi::triangular_efn" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<ksi::triangular_efn> A {{4.5, 1.0}, {-4.3, 1.0}, {5.6, 1.0}, {0.4, 1.0}, {7.7, 1.0}, {4.2, 1.0}}; 
      std::cout << "input:" << std::endl;
      ksi::print(A);
      std::cout << "output for parameter xi:" << std::endl;
      for (double xi = 0; xi <= 1.0; xi += 0.1)
      {
         auto K = A;
         debug(xi);
         ksi::sort(K, xi);
         ksi::print(K);
      }
   }
   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "type: ksi::gaussian_efn" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<ksi::gaussian_efn> A {{4.5, 1.0}, {-4.3, 1.0}, {5.6, 1.0}, {0.4, 1.0}, {7.7, 1.0}, {4.2, 1.0}}; 
      std::cout << "input:" << std::endl;
      ksi::print(A);
      std::cout << "output for parameter xi:" << std::endl;
      for (double xi = 0; xi <= 1.0; xi += 0.1)
      {
         auto K = A;
         debug(xi);
         ksi::sort(K, xi);
         ksi::print(K);
      }
   }
   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "type: ksi::gaussian_efn" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<ksi::gaussian_efn> A {{5.5, 0.5}, {6.0, 3.0}, {4.5, 1.0}, {-4.3, 1.0}, {5.6, 1.0}, {0.4, 2.0}, {7.7, 1.0}, {4.2, 1.5}}; 
      std::cout << "input:" << std::endl;
      ksi::print(A);
      std::cout << "output for parameter xi:" << std::endl;
      for (double xi = 0; xi <= 1.0; xi += 0.1)
      {
         auto K = A;
         debug(xi);
         ksi::sort(K, xi);
         ksi::print(K);
      }
   }

}

void example_owa()
{
   {
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<double> X {4.5, -3.2, 5.7, 2.6, 0.5};
      std::vector<double> W {0.1,  0.2, 0.2, 0.1, 0.4};
      try 
      {
         double result = ksi::owa<double>(X, W);
         ksi::print(X);
         ksi::print(W);
         debug(result);
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::vector<ksi::gaussian_efn> X {{4.5, 0.4}, {-3.2, 0.1}, {5.7, 0.3}, {2.6, 0.1}, {0.5, 0.2}};
      std::vector<double> W {0.1,  0.2, 0.2, 0.1, 0.4};
      try 
      {
         const double xi {0.3}; 
         auto result = ksi::owa(X, W, xi);
         ksi::print(X);
         ksi::print(W);
         debug(xi);
         debug(result);
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "minimum" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;

      std::vector<ksi::gaussian_efn> X {{4.5, 0.4}, {-3.1, 1.1}, {-3.2, 0.1}, {5.7, 0.3}, {2.5, 0.2}, {2.8, 0.1}, {0.5, 0.2}, {2.7, 0.3}, {2.6, 0.1}};
      std::vector<double> W            {1.0,  0, 0, 0, 0, 0, 0, 0, 0};
      try 
      {
         ksi::print(X);
         ksi::print(W);
         for (double xi = 0.0; xi <= 1.0; xi += 0.1)
         {
            auto result = ksi::owa(X, W, xi);
            debug(xi);
            debug(result);
         }
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }

   }
   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "average" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;

      std::vector<ksi::gaussian_efn> X {{4.5, 0.4}, {-3.1, 1.1}, {-3.2, 0.1}, {5.7, 0.3}, {2.5, 0.2}, {2.8, 0.1}, {0.5, 0.2}, {2.7, 0.3}, {2.6, 0.1}};
      std::vector<double> W            {1.0/9.0,  1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0};
      try 
      {
         ksi::print(X);
         ksi::print(W);
         for (double xi = 0.0; xi <= 1.0; xi += 0.1)
         {
            auto result = ksi::owa(X, W, xi);
            debug(xi);
            debug(result);
         }
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "median" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;

      std::vector<ksi::gaussian_efn> X {{4.5, 0.4}, {-3.1, 1.1}, {-3.2, 0.1}, {5.7, 0.3}, {2.5, 0.2}, {2.8, 0.1}, {0.5, 0.2}, {2.7, 0.3}, {2.6, 0.1}};
      std::vector<double> W            {0,  0, 0, 0, 1, 0, 0, 0, 0};
      try 
      {
         ksi::print(X);
         ksi::print(W);
         for (double xi = 0.0; xi <= 1.0; xi += 0.1)
         {
            auto result = ksi::owa(X, W, xi);
            debug(xi);
            debug(result);
         }
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }
   }

   {
      std::cout << "-------------------------------------------" << std::endl;
      std::cout << "random numbers" << std::endl;
      std::cout << "-------------------------------------------" << std::endl;

      const int n {11};
      std::vector<ksi::gaussian_efn> X;
      std::vector<double> W; 

      std::default_random_engine silnik (std::chrono::system_clock::now().time_since_epoch().count());
      std::uniform_real_distribution<double> core_distro (-10, 10);
      std::uniform_real_distribution<double> fuzzyfication_distro (0.01, 3);

      double sum {0.0};
      for (int i = 0; i < n; ++i)
      {
         X.push_back({core_distro(silnik), fuzzyfication_distro(silnik)});
         std::uniform_real_distribution<double> weight_distro (0.0, 1.0 - sum);
         auto liczba = weight_distro(silnik);
         sum += liczba;
         W.push_back(liczba);
      }
      std::shuffle(W.begin(), W.end(), silnik);

      debug(sum);
      for (auto & w : W)
      {
         w /= sum; 
      }
      try 
      {
         ksi::print(X);
         ksi::print(W);
         for (double xi = 0.0; xi <= 1.0; xi += 0.1)
         {
            auto result = ksi::owa(X, W, xi);
            debug(xi);
            debug(result);
         }
      }
      catch (const std::string & str)
      {
         std::cout << str << std::endl;
      }
   }

}

void example_floydwarshall()
{
   {
      std::cout << "### example 1" << std::endl; 

      // Floyd-Warshall algorithm 
      ksi::graph<ksi::triangular_efn> G; // graph 
      G.add_edge(1, 2, {25, 1});
      G.add_edge(1, 3, {15, 1});
      G.add_edge(2, 1, {12, 1});
      G.add_edge(2, 3, {19, 2});
      G.add_edge(3, 1, {10, 3});
      G.add_edge(3, 4, {12, 2});
      G.add_edge(4, 2, {8, 1});
      G.add_edge(4, 1, {9, 2});

      std::cout << "graph:" << std::endl;
      std::cout << G << std::endl;

      const double xi {0.3};
      auto [d, p] = ksi::floyd_warshall(G, xi);
      std::cout << "distance matrix" << std::endl;
      ksi::print (std::cout, d);
      std::cout << "predecessor matrix" << std::endl;
      ksi::print (std::cout, p);
      std::cout << "paths" << std::endl;
      print_paths(std::cout, d, p);
      std::cout << std::endl;
      std::cout << "----------------------" << std::endl;
      std::cout << std::endl;

   }
   {
      std::cout << "### example 2" << std::endl; 

      // Floyd-Warshall algorithm 
      ksi::graph<ksi::triangular_efn> G; // graph 
      G.add_edge(1, 3, { 6, 8});
      G.add_edge(2, 1, { 9, 5});
      G.add_edge(2, 4, { 2, 9});
      G.add_edge(3, 4, {13, 9});
      G.add_edge(3, 6, { 5, 7});
      G.add_edge(4, 1, { 5, 9});
      G.add_edge(4, 6, { 17, 8});
      G.add_edge(4, 7, { 3, 7});
      G.add_edge(5, 2, { 5, 8});
      G.add_edge(5, 4, { 8, 8});
      G.add_edge(6, 7, {12, 7});
      G.add_edge(7, 5, { 5, 8});

      std::cout << "graph:" << std::endl;
      std::cout << G << std::endl;

      const double xi {0.1};
      auto [d, p] = ksi::floyd_warshall(G, xi);
      std::cout << "xi: " << xi << std::endl;
      std::cout << "distance matrix" << std::endl;
      ksi::print (std::cout, d);
      std::cout << "predecessor matrix" << std::endl;
      ksi::print (std::cout, p);
      std::cout  << "paths" << std::endl;
      print_paths(std::cout, d, p);
      std::cout << std::endl;
      std::cout << "----------------------" << std::endl;
      std::cout << std::endl;

   }

   {
      std::cout << "### example 3" << std::endl; 

      // Floyd-Warshall algorithm 
      ksi::graph<ksi::gaussian_efn> G; // graph 
      G.add_edge(1, 3, { 6, 8});
      G.add_edge(2, 1, { 9, 5});
      G.add_edge(2, 4, { 2, 9});
      G.add_edge(3, 4, {13, 9});
      G.add_edge(3, 6, { 5, 7});
      G.add_edge(4, 1, { 5, 9});
      G.add_edge(4, 6, { 17, 8});
      G.add_edge(4, 7, { 3, 7});
      G.add_edge(5, 2, { 5, 8});
      G.add_edge(5, 4, { 8, 8});
      G.add_edge(6, 7, {12, 7});
      G.add_edge(7, 5, { 5, 8});

      std::cout << "graph:" << std::endl;
      std::cout << G << std::endl;

      const double xi {0.5};
      auto [d, p] = ksi::floyd_warshall(G, xi);
      std::cout << "xi: " << xi << std::endl;
      std::cout << "distance matrix" << std::endl;
      ksi::print (std::cout, d);
      std::cout << "predecessor matrix" << std::endl;
      ksi::print (std::cout, p);
      std::cout  << "paths" << std::endl;
      print_paths(std::cout, d, p);
      std::cout << std::endl;
      std::cout << "----------------------" << std::endl;
      std::cout << std::endl;

   }

}

void example_linear_regression()
{
   std::cout << std::endl;
   std::cout << "==========================" << std::endl;
   std::cout << "EXAMPLE: LINEAR REGRESSION" << std::endl;
   std::cout << "==========================" << std::endl;
   std::cout << std::endl;

   {
      std::cout << "double" << std::endl;
      using T = double; 
      ksi::linear_regression<T> lr; 

      std::vector<std::vector<T>> points {{2, 1}, {3, 1}, {5, 1}, {7, 1}, {11, 1}}; 
      std::vector<std::vector<T>> output {{1}, {2}, {3}, {4}, {5}}; 

      auto coefficients = lr.elaborate_coefficients(points, output); 
      std::cout << "points:" << std::endl; 
      ksi::print(points); 
      std::cout << "output:" << std::endl; 
      ksi::print(output); 
      std::cout << "coefficients:" << std::endl; 
      ksi::print(coefficients); 

      std::cout << "----------------------" << std::endl; 
   }

   {
      std::cout << "ksi::gaussian_efn" << std::endl;
      using T = ksi::gaussian_efn;
      ksi::linear_regression<T> lr;

      std::vector<std::vector<T>> points {{ {2, 0.1}, {1, 0.1} }, { {3, 0.2}, {1, 0.2} }, { {5, 0.3}, {1, 0.1} }, { {7, 0.4}, {1, 0.1} }, { {11, 0.4}, {1, 0.2} }};
      std::vector<std::vector<T>> output {{ {1, 0.2} }, { {2, 0.1} }, { {3, 0.2} }, { {4, 0.1} }, { {5, 0.3} }};

      auto coefficients = lr.elaborate_coefficients(points, output);
      std::cout << "points:" << std::endl;
      ksi::print(points);
      std::cout << "output:" << std::endl;
      ksi::print(output);
      std::cout << "coefficients:" << std::endl;
      ksi::print(coefficients);

      std::cout << "----------------------" << std::endl;
   }
   {
      std::cout << "ksi::gaussian_efn" << std::endl;
      using T = ksi::gaussian_efn;
      ksi::linear_regression<T> lr;

      std::vector<std::vector<T>> points 
      {
         { {1.0, 0.1}, {1, 0.1} },
            { {2.0, 0.2}, {1, 0.2} }, 
            { {3.0, 0.3}, {1, 0.1} }, 
            { {4.0, 0.4}, {1, 0.1} }, 
            { {5.0, 0.4}, {1, 0.2} }
      };
      std::vector<std::vector<T>> output 
      {
         { {1.5, 0.2} }, 
            { {4.5, 0.1} }, 
            { {5.5, 0.2} }, 
            { {8.2, 0.1} }, 
            { {9.5, 0.3} }
      };

      auto coefficients = lr.elaborate_coefficients(points, output);
      std::cout << "points:" << std::endl;
      ksi::print(points);
      std::cout << "output:" << std::endl;
      ksi::print(output);
      std::cout << "coefficients:" << std::endl;
      ksi::print(coefficients);

      std::cout << "----------------------" << std::endl;
   }
}

//---------------------
int main ()
{
   // fuzzy_operations();
   // example_1();
   // example_2();
   // return 0;

   const bool comparison {true};
   const bool sortowanie {true};
   const bool floydwarshall {true};
   const bool owa {true};
   const bool linear_regression {true};

   if (comparison)
      example_comparison();
   if (sortowanie)
      example_sorting();
   if (floydwarshall)
      example_floydwarshall();
   if (owa)
      example_owa();
   if (linear_regression)
      example_linear_regression();
   return 0;
}

