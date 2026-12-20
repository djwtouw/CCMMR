#include <Rcpp.h>
#include <RcppEigen.h>
#include <Eigen/Eigen>
#include <iostream>
#include <algorithm>
#include <list>
#include <utility>
#include <limits>
#include <cmath>

//[[Rcpp::depends(RcppEigen)]]


// Convert a set of keys (row, col) and values into a sparse matrix, requires
// the input to be already column major
Eigen::SparseMatrix<double>
sparse_from_dok(const Eigen::Matrix<int, 2, Eigen::Dynamic>& M_idx,
                const Eigen::VectorXd& M_val, int n_rows, int n_cols)
{
    Eigen::SparseMatrix<double> result(n_rows, n_cols);

    int nnz = int(M_val.size());
    int count = 1;
    int max_count = 1;

    // Count maximum number of nonzero values per column
    for (int i = 1; i < nnz; i++) {
        if (M_idx(1, i) == M_idx(1, i - 1)) {
            count++;
        } else {
            max_count = std::max(count, max_count);
            count = 1;
        }
    }

    // Reserve memory for the sparse matrix
    result.reserve(Eigen::VectorXi::Constant(n_cols, max_count));

    // Insert the elements
    for (int i = 0; i < nnz; i++) {
        if (M_idx(0, i) > M_idx(1, i)) {
            result.insert(M_idx(0, i), M_idx(1, i)) = M_val(i);
        }
    }

    // Compress
    result.makeCompressed();

    return result;
}


struct CCMMConstants {
    Eigen::MatrixXd X;
    double eps_conv;
    double eps_fusions;
    double dist_floor;
    double kappa_eps = 0.5;
    double kappa_pen = 1.0;
    double sq_norm_X;
    int burn_in;
    int max_iter;
    bool use_target;

    CCMMConstants(const Eigen::MatrixXd& X,
                  const Eigen::SparseMatrix<double>& W,
                  double eps_conv, double eps_fusions, int burn_in,
                  int max_iter, bool scale, bool use_target) :
                  X(X), eps_conv(eps_conv), eps_fusions(eps_fusions),
                  burn_in(burn_in), max_iter(max_iter), use_target(use_target)
    {
        // Precompute ||X||^2 once for the fit term of the loss function
        sq_norm_X = X.squaredNorm();

        // Floor that guards the 1 / ||m_k - m_l|| coefficients of C_0 against a
        // division by zero.
        dist_floor = 1e-6 * eps_fusions;

        // Failsafe 1, in case eps_fusions is zero.
        if (!(dist_floor > 0)) {
            double rms = std::sqrt(sq_norm_X / std::max(1, int(X.cols())));
            dist_floor = 1e-12 * rms;
        }

        // Failsafe 2, in case failsafe 1 did not produce a positive floor.
        if (!(dist_floor > 0)) {
            dist_floor = std::numeric_limits<double>::min();
        }

        // Scaling constants for the loss function
        if (scale) {
            double norm_X = X.norm();

            kappa_eps = 1 / (2 * norm_X * norm_X);
            kappa_pen = 1 / (norm_X * W.sum());
        }
    }
};


struct CCMMVariables {
    // Variables used in the minimization
    Eigen::MatrixXd M;
    Eigen::MatrixXd XU;
    Eigen::SparseMatrix<double> U;
    Eigen::SparseMatrix<double> UWU;
    Eigen::SparseMatrix<double> D;
    Eigen::ArrayXd cluster_sizes;

    // Variables to construct the merge table
    Eigen::ArrayXi observation_labels;
    Eigen::ArrayXXi merge_table;
    Eigen::ArrayXd merge_height;
    int merge_table_index = 0;

    // Additional information
    double loss = 0;
    int n_iterations = 0;

    // Smallest pairwise distance currently stored in D. Maintained by
    // update_distances() so fuse() can skip the full fusion-candidate scan
    // whenever no distance is small enough to trigger a fusion.
    double min_distance = std::numeric_limits<double>::infinity();


    void update_distances()
    {
        // Compute the pairwise distances, tracking the smallest one so that
        // fuse() can cheaply rule out fusions without a separate scan.
        double mn = std::numeric_limits<double>::infinity();
        for (int j = 0; j < D.outerSize(); j++) {
            for (Eigen::SparseMatrix<double>::InnerIterator it(D, j); it; ++it) {
                int i = int(it.row());
                if (i == j) continue;

                double d = (M.col(i) - M.col(j)).norm();
                it.valueRef() = d;
                if (d < mn) mn = d;
            }
        }
        min_distance = mn;
    }


    void set_distances()
    {
        // Copy UWU to get the same sparsity structure
        D = UWU;

        // Compute the pairwise distances
        update_distances();
    }


    CCMMVariables(const Eigen::MatrixXd& X,
                  const Eigen::SparseMatrix<double>& W) : M(X), XU(X), UWU(W)
    {
        int n = int(M.cols());

        // Cluster membership matrix
        U = Eigen::SparseMatrix<double>(n, n); U.setIdentity();

        // Array with cluster sizes
        cluster_sizes = Eigen::ArrayXd::Ones(n);

        // Initialize observation labels as -1, ..., -n
        observation_labels = Eigen::ArrayXi(n);
        for (int i = 0; i < n; i++) {
            observation_labels(i) = -i - 1;
        }

        // Initialize the merge table
        merge_table = Eigen::ArrayXXi(2, n - 1);

        // Initialize merge height vector
        merge_height = Eigen::ArrayXd(n - 1);

        // Compute the relevant distances based on the nonzero elements of the
        // weight matrix
        set_distances();
    }


    double loss_fusions(const CCMMConstants& constants, double lambda) const
    {
        // Paper equivalent: kappa_eps * ||X - U M||^2. Expand the squared
        // norm and use the maintained aggregates XU = X * U and cluster_sizes
        // (n_j): ||X - M U^T||^2 = ||X||^2 - 2 <XU, M> + sum_j n_j ||M_j||^2.
        double cross = (XU.array() * M.array()).sum();
        double fitted = (M.colwise().squaredNorm().transpose().array()
                         * cluster_sizes).sum();
        double fit = constants.sq_norm_X - 2.0 * cross + fitted;
        double result = constants.kappa_eps * fit;

        // Initialize sum for penalty term
        double penalty = 0.0;

        // Compute the penalty term
        for (int j = 0; j < UWU.outerSize(); j++) {
            // Iterator for D
            Eigen::SparseMatrix<double>::InnerIterator D_it(D, j);

            for (Eigen::SparseMatrix<double>::InnerIterator it(UWU, j); it; ++it) {
                int i = int(it.row());

                if (i > j) {
                    penalty += it.value() * D_it.value();
                }

                // Continue iterator for D
                ++D_it;
            }
        }

        return result + lambda * constants.kappa_pen * penalty;
    }


    void update(const CCMMConstants& constants, double lambda, int iter)
    {
        const double kappa_eps = constants.kappa_eps;
        const double kappa_pen = constants.kappa_pen;
        const double dist_floor = constants.dist_floor;
        const int burn_in = constants.burn_in;

        // Due to Eigen following colmajor conventions, this function computes
        // the transpose of the update that is shown in the paper.
        // Number of variables (p) and current number of clusters (c)
        int p = int(M.rows());
        int c = int(M.cols());

        // Initialize M_update
        Eigen::MatrixXd M_update = Eigen::MatrixXd::Zero(p, c);

        // Paper equivalent: diagonal of U^T U + gamma * D0
        Eigen::ArrayXd diagonal = Eigen::ArrayXd::Zero(c);

        // Precompute lambda * kappa_pen / (2 * kappa_eps)
        double gamma = lambda * kappa_pen / (2 * kappa_eps);

        // Paper equivalent: gamma * (D0 - C0) * M0. Can also be seen as
        // gamma * abs(C) * M0 as D0 is twice the diagonal of C and all
        // off-diagonal elements of C are negative
        for (int j = 0; j < UWU.outerSize(); j++) {
            // Iterator for D
            Eigen::SparseMatrix<double>::InnerIterator D_it(D, j);

            for (Eigen::SparseMatrix<double>::InnerIterator it(UWU, j); it; ++it) {
                int i = int(it.row());

                if (i > j) {
                    double w_ij = it.value();

                    // Compute gamma * UWU_ij / ||m_i - m_j||
                    double temp1 = D_it.value();
                    temp1 = gamma * w_ij / std::max(temp1, dist_floor);

                    for (int row = 0; row < p; row++) {
                        double temp2 = temp1 * (M(row, i) + M(row, j));

                        M_update(row, i) += temp2;
                        M_update(row, j) += temp2;
                    }

                    diagonal(i) += temp1;
                    diagonal(j) += temp1;
                }

                // Continue iterator for D
                ++D_it;
            }
        }

        // Paper equivalent: add U^t * X to the update
        M_update += XU;

        // Finish the diagonal matrix and multiply the update with its inverse
        diagonal = 2 * diagonal + cluster_sizes;

        for (int i = 0; i < c; i++) {
            M_update.col(i) /= diagonal(i);
        }

        // Apply step-doubling
        if (iter > burn_in) {
            M_update = 2 * M_update - M;
        }

        // Set new M
        M = M_update;

        // Update pairwise distances
        update_distances();
    }


    Eigen::SparseMatrix<double> fusion_candidates(double eps_fusions,
                                                  int& n_clusters_new,
                                                  Eigen::ArrayXi& membership)
    {
        // Preliminaries
        int n = int(M.cols());
        int cluster = 1;
        Eigen::ArrayXi cluster_membership = Eigen::ArrayXi::Zero(n);

        // Find fusion candidates
        for (int j = 0; j < UWU.outerSize(); j++) {
            if (cluster_membership(j) == 0) {
                cluster_membership(j) = cluster;
                cluster++;

                // Iterator for D
                Eigen::SparseMatrix<double>::InnerIterator D_it(D, j);

                for (Eigen::SparseMatrix<double>::InnerIterator it(UWU, j); it; ++it) {
                    int i = int(it.row());

                    if (i > j) {
                        if (D_it.value() <= eps_fusions) {
                            cluster_membership(i) = cluster_membership(j);
                        }
                    }

                    // Continue iterator for D
                    ++D_it;
                }
            }
        }

        // Number of clusters after this fusion pass
        n_clusters_new = cluster - 1;

        // If no clusters were merged, the membership matrix would just be the
        // identity. Skip constructing it entirely; the caller detects the
        // no-fusion case via n_clusters_new == n and does no work.
        if (n_clusters_new == n) {
            return Eigen::SparseMatrix<double>();
        }

        // Hand the (0-based) membership out so the caller can aggregate UWU
        // without forming explicit matrix products
        membership = cluster_membership - 1;

        // Make a set of triplets from which to fill the new membership matrix
        // of the form (i, j, value)
        std::vector<Eigen::Triplet<int>> elements(n);
        for (int i = 0; i < n; i++) {
            elements[i] = Eigen::Triplet<int>(i, cluster_membership(i) - 1, 1);
        }

        // Construct the new membership matrix
        Eigen::SparseMatrix<double> result(n, cluster - 1);
        result.setFromTriplets(elements.begin(), elements.end());
		result.makeCompressed();

        return result;
    }


    bool fuse(double eps_fusions, double lambda)
    {
        // A fusion can only happen if some pairwise distance is at or below
        // eps_fusions.
        if (min_distance > eps_fusions) {
            return false;
        }

        int n_clusters_new;
        Eigen::ArrayXi membership;
        auto U_new = fusion_candidates(eps_fusions, n_clusters_new, membership);

        if (n_clusters_new < int(M.cols())) {
            // Aggregate UWU into the new cluster weight matrix. This is
            // mathematically equal to the strictly-lower-triangular part of
            // U_new^T * UWU * U_new (the only part the solver ever reads), but
            // computed directly from the membership map in O(nnz) instead of
            // forming two sparse matrix products.
            //
            // UWU is stored strictly lower triangular (row > col), so each
            // off-diagonal weight between two old clusters is visited once.
            // Old clusters that merge into the same new cluster (a == b) fall
            // on the diagonal, which is never read, so they are dropped.
            {
                std::vector<Eigen::Triplet<double>> agg;
                agg.reserve(UWU.nonZeros());

                for (int j = 0; j < UWU.outerSize(); j++) {
                    int b0 = membership(j);
                    for (Eigen::SparseMatrix<double>::InnerIterator it(UWU, j); it; ++it) {
                        int a = membership(int(it.row()));
                        int b = b0;

                        if (a == b) continue;
                        if (a < b) std::swap(a, b);

                        agg.emplace_back(a, b, it.value());
                    }
                }

                Eigen::SparseMatrix<double> UWU_new(n_clusters_new, n_clusters_new);
                UWU_new.setFromTriplets(agg.begin(), agg.end());
                UWU_new.makeCompressed();
                UWU = UWU_new;
            }

            // Update of XU
            XU = XU * U_new;

            // New cluster sizes and new M
            Eigen::ArrayXd cluster_sizes_new = Eigen::ArrayXd::Zero(U_new.cols());
            Eigen::MatrixXd M_new = Eigen::MatrixXd::Zero(M.rows(), U_new.cols());

            // Array to hold the number of clusters merged into a new cluster
            // for the purpose of constructing new merge table entries
            Eigen::ArrayXi merge_cluster_sizes = Eigen::ArrayXi::Zero(U_new.cols());

            for (int j = 0; j < U_new.outerSize(); j++) {
                for (Eigen::SparseMatrix<double>::InnerIterator it(U_new, j); it; ++it) {
                    int i = int(it.row());

                    // Set new cluster size
                    cluster_sizes_new(j) += cluster_sizes(i);

                    // Set new columns of M
                    M_new.col(j) += M.col(i) * cluster_sizes(i);

                    // Count the number of clusters from the previous
                    // clustering that make up each new cluster
                    merge_cluster_sizes(j) += 1;
                }
            }

            // Compute weighted average for columns of M
            for (int i = 0; i < M_new.cols(); i++) {
                M_new.col(i) /= cluster_sizes_new(i);
            }

            // Adding entries to the merge table
            // Indices of clusters that are formed from more than one cluster
            // based on U_new
            // TODO: Make loop stop after we know that we had all clusters that are made up of other clusters
            for (int U_new_col = 0; U_new_col < merge_cluster_sizes.size(); U_new_col++) {
                if (merge_cluster_sizes(U_new_col) > 1) {
                    // Find out which previous clusters make up the new cluster
                    // Get the first actual observation for each cluster
                    Eigen::ArrayXi components(merge_cluster_sizes(U_new_col));

                    int component_i = 0;
                    for (Eigen::SparseMatrix<double>::InnerIterator it(U_new, U_new_col); it; ++it) {
                        // U_col is the column in U which stores which actual
                        // observations form cluster U_col_new
                        int U_col = int(it.row());

                        // Get the index of the first nonzero element of column
                        // U_col. This is (based on index) the first actual
                        // observation that is part of (old) cluster U_col
                        Eigen::SparseMatrix<double>::InnerIterator it_U(U, U_col);
                        components(component_i) = int(it_U.row());

                        // Increment component index
                        component_i++;
                    }

                    for (component_i = 1; component_i < components.size(); component_i++) {
                        // Set the merge table entries
                        merge_table(0, merge_table_index) = observation_labels(components(component_i - 1));
                        merge_table(1, merge_table_index) = observation_labels(components(component_i));

                        // Record the height at which the merge occurred
                        merge_height(merge_table_index) = lambda;

                        merge_table_index++;

                        // Update the labels that are used to make the entries
                        observation_labels(components(component_i - 1)) = merge_table_index;
                        observation_labels(components(component_i)) = merge_table_index;
                    }

                    // Update all the labels, some are still pointing to an old
                    // entry of the merge table
                    for (component_i = 0; component_i < components.size(); component_i++) {
                        observation_labels(components(component_i)) = merge_table_index;
                    }
                }
            }

            // Update U
            U = U * U_new;

            // Set M and cluster_sizes to their updates
            M = M_new;
            cluster_sizes = cluster_sizes_new;

            // Set distances based on the new clusters
            set_distances();

            return true;
        }

        return false;
    }


    bool has_converged(double l_old, double l_new, double l_target,
                       double eps_conv, bool use_target)
    {
        if (!use_target) {
            return (l_old - l_new) / l_new <= eps_conv;
        }

        return (l_new - l_target) / l_target <= eps_conv;
    }


    std::tuple<Eigen::VectorXd, Eigen::VectorXd>
    minimize(const CCMMConstants& constants, double lambda, double loss_target,
             bool save_convergence_norms)
    {
        // Preliminaries
        int iter = 0;

        // Fuse clusters that already lie within eps_fusions of each other before
        // the first update.
        if (lambda > 0) {
            while (fuse(constants.eps_fusions, lambda)) {}
        }

        double loss_1 = loss_fusions(constants, lambda);
        double loss_0 = (2 + constants.eps_conv) * loss_1;

        // Track loss value during iterations
        Eigen::VectorXd losses(constants.max_iter + 1);
        losses(0) = loss_1;

        // Track difference between iterates
        Eigen::VectorXd delta_iterates;
        Eigen::MatrixXd A0;
        Eigen::MatrixXd A1;

        // Only compute A0 and allocate resources if the differences are tracked
        if (save_convergence_norms) {
            // Ensure that delta_iterates is properly sized
            delta_iterates.resize(constants.max_iter);

            // Compute A0
            A0 = M * U.transpose();
        }

        while (!has_converged(loss_0, loss_1, loss_target,
                              constants.eps_conv, constants.use_target) &&
                                  (iter < constants.max_iter) && lambda > 0) {
            // Compute update for M
            update(constants, lambda, iter);

            // Boolean to store whether fusions occurred
            bool clusters_fused = false;

            // Keep fusing while there are eligible fusions
            while (fuse(constants.eps_fusions, lambda)) {
                clusters_fused = true;
            }

            // Update loss values, if cluster fusions occurred, set the
            // previous loss to a value such that at least one more minimizing
            // iteration is performed
            if (clusters_fused) {
                loss_1 = loss_fusions(constants, lambda);
                loss_0 = (2 + constants.eps_conv) * loss_1;
            } else {
                loss_0 = loss_1;
                loss_1 = loss_fusions(constants, lambda);
            }

            // Check for user interrupt
            Rcpp::checkUserInterrupt();

            iter++;

            // Add loss to the vector keeping track of the loss values
            losses(iter) = loss_1;

            // If tracking, compute the norm of the difference between the
            // iterates of A
            if (save_convergence_norms) {
                // Compute updated version of A
                A1 = M * U.transpose();

                // Compute the difference between A0 and A1
                delta_iterates(iter - 1) = (A0 - A1).norm();

                // Update A0
                A0 = A1;
            }
        }

        // Minimization result
        n_iterations = iter;
        loss = loss_1;

        // Resize the losses vector
        losses.conservativeResize(iter + 1);

        // Resize the iterate differences vector
        if (save_convergence_norms) {
            delta_iterates.conservativeResize(iter);
        }

        return std::make_tuple(losses, delta_iterates);
    }


    int num_clusters()
    {
        int result = int(M.cols());

        return result;
    }
};


struct CCMMResults {
    // Clusterpath and info variables
    Eigen::ArrayXXd clusterpath;
    Eigen::ArrayXXd info_d;
    Eigen::ArrayXXi info_i;
    bool save_clusterpath;
    int info_index;

    // Merge table variables
    Eigen::ArrayXXi merge;
    Eigen::ArrayXd height;
    int merge_index;

    CCMMResults(int n_obs, int n_vars, int n_lambdas, bool save_clusterpath) :
                save_clusterpath(save_clusterpath)
    {
        merge = Eigen::ArrayXXi(2, n_obs - 1);
        height = Eigen::ArrayXd(n_obs - 1);
        info_d = Eigen::ArrayXXd(2, n_lambdas);
        info_i = Eigen::ArrayXXi(2, n_lambdas);
        merge_index = 0;
        info_index = 0;

        if (save_clusterpath) {
            clusterpath = Eigen::ArrayXXd(n_vars, n_obs * n_lambdas);
        }
    }

    void add_results(const CCMMVariables& variables, double lambda)
    {
        if (save_clusterpath) {
            int start_idx = info_index * int(variables.U.rows());

            for (int j = 0; j < variables.U.outerSize(); j++) {
                for (Eigen::SparseMatrix<double>::InnerIterator it(variables.U, j); it; ++it) {
                    int i = int(it.row());
                    clusterpath.col(start_idx + i) = variables.M.col(j);
                }
            }
        }

        // Add entries to the info array
        info_d(0, info_index) = lambda;
        info_d(1, info_index) = variables.loss;
        info_i(0, info_index) = variables.n_iterations;
        info_i(1, info_index) = int(variables.U.cols());

        info_index++;

        // Add entries to the merge table
        for (int i = merge_index; i < variables.merge_table_index; i++) {
            merge(0, i) = variables.merge_table(0, i);
            merge(1, i) = variables.merge_table(1, i);
            height(i) = variables.merge_height(i);
        }

        merge_index = variables.merge_table_index;
    }

    void finalize()
    {
        merge.conservativeResize(2, merge_index);
        height.conservativeResize(merge_index);
    }
};


Rcpp::List stdListToRcppList(const std::list<Eigen::VectorXd>& l)
{
    Rcpp::List result(l.size());

    // Fill the list
    int i = 0;
    for (const Eigen::VectorXd& vec : l) {
        result[i++] = Eigen::VectorXd(vec);
    }

    return result;
}


//[[Rcpp::export(.convex_clusterpath)]]
Rcpp::List
convex_clusterpath(const Eigen::MatrixXd& X,
                   const Eigen::MatrixXi& W_idx,
                   const Eigen::VectorXd& W_val,
                   const Eigen::VectorXd& lambdas,
                   const Eigen::VectorXd& target_losses,
                   double eps_conv,
                   double eps_fusions,
                   bool scale,
                   bool save_clusterpath,
                   bool use_target,
                   bool save_losses,
                   bool save_convergence_norms,
                   int burnin_iter,
                   int max_iter_conv)
{
    // Number of observations to clusters
    int n_obs = int(X.cols());
    int n_vars = int(X.rows());
    int n_lambdas = int(lambdas.size());

    // Sparse weight matrix
    Eigen::SparseMatrix<double> W = sparse_from_dok(W_idx, W_val, n_obs, n_obs);

    // Cluster membership matrix
    Eigen::SparseMatrix<double> U(n_obs, n_obs); U.setIdentity();

    // Initialize CCMM structs
    CCMMVariables variables(X, W);
    CCMMConstants constants(X, W, eps_conv, eps_fusions, burnin_iter,
                            max_iter_conv, scale, use_target);
    CCMMResults results(n_obs, n_vars, n_lambdas, save_clusterpath);

    // Linked list for storing the losses for each minimization
    std::list<Eigen::VectorXd> losses;

    // Linked list for storing the differences between the iterates for each
    // minimization
    std::list<Eigen::VectorXd> convergence_norms;

    // Minimize the convex clustering loss function for each lambda
    for (int i = 0; i < n_lambdas; i++) {
        auto [losses_i, convergence_norms_i] = variables.minimize(
            constants, lambdas(i), target_losses(i), save_convergence_norms
        );
        results.add_results(variables, lambdas(i));

        // Add losses for this minimization to the list
        if (save_losses) {
            losses.push_back(losses_i);
        }

        // Add the differences between the iterates to the list
        if (save_convergence_norms) {
            convergence_norms.push_back(convergence_norms_i);
        }
    }

    // Do some cleaning up on the variables
    results.finalize();

    // Return result as a list with all relevant variables
    Rcpp::List res = Rcpp::List::create(
        Rcpp::Named("clusterpath") = results.clusterpath,
        Rcpp::Named("merge") = results.merge,
        Rcpp::Named("height") = results.height,
        Rcpp::Named("info_i") = results.info_i,
        Rcpp::Named("info_d") = results.info_d
    );

    if (save_losses) {
        res["losses"] = stdListToRcppList(losses);
    }

    if (save_convergence_norms) {
        res["convergence_norms"] = stdListToRcppList(convergence_norms);
    }

    return res;
}


//[[Rcpp::export(.convex_clustering)]]
Rcpp::List
convex_clustering(const Eigen::MatrixXd& X,
                  const Eigen::MatrixXi& W_idx,
                  const Eigen::VectorXd& W_val,
                  double eps_conv,
                  double eps_fusions,
                  bool scale,
                  bool save_clusterpath,
                  int burnin_iter,
                  int max_iter_conv,
                  int target_low,
                  int target_high,
                  int max_iter_phase_1,
                  int max_iter_phase_2,
                  int verbose,
                  double lambda_init,
                  double factor)
{
    // Number of observations to clusters
    int n_obs = int(X.cols());
    int n_vars = int(X.rows());

    // Sparse weight matrix
    Eigen::SparseMatrix<double> W = sparse_from_dok(W_idx, W_val, n_obs, n_obs);

    // Cluster membership matrix
    Eigen::SparseMatrix<double> U(n_obs, n_obs); U.setIdentity();

    // Initialize CCMM structs
    CCMMVariables variables(X, W);
    CCMMConstants constants(X, W, eps_conv, eps_fusions, burnin_iter,
                            max_iter_conv, scale, false);
    CCMMResults results(n_obs, n_vars, target_high - target_low + 1, save_clusterpath);

    // Counters to keep track of the number of minimizations
    int phase_1_instances_solved = 0;
    int phase_2_instances_solved = 0;

    // Variables for lambda
    double lambda = lambda_init / (1 + factor) - 1e-8;
    double lambda_lb = lambda;
    double lambda_ub = lambda;
    double lambda_target = lambda;

    // Set current target for number of clusters
    int current_target = std::min(n_obs - 1, target_high);

    // Minimize loss for lambda = 0
    static_cast<void>(variables.minimize(constants, 0, -1.0, false));

    // Create variables struct to store the result if the target has been
    // found
    CCMMVariables variables_target = variables;

    // Create variables struct to have a warm start to return to while
    // continuously increasing lambda when looking for the current target
    CCMMVariables variables_lb = variables;

    // Count the number of targets that were found
    int targets_found = 0;

    // If the number of observations is part of the target interval, add the
    // solution for lambda = 0
    if (target_high == n_obs) {
        if (verbose > 0) {
            Rcpp::Rcout << "Searching for " << n_obs << " clusters\n";
            Rcpp::Rcout << "    lambda = 0 | number of clusters: " << n_obs << "\n";
        }

        results.add_results(variables_target, 0);

        // Increment the counter for the number of targets found
        targets_found++;
    }

    // Settings for printing information
    Rcpp::Rcout << std::fixed;
    Rcpp::Rcout.precision(5);

    while (current_target >= target_low) {
        if (verbose > 0) {
            Rcpp::Rcout << "Searching for " << current_target << " clusters\n";
            Rcpp::Rcout << "Phase 1: acquiring lower bound for lambda\n";
        }

        // Set warm start
        variables = variables_target;
        lambda = (lambda_target + 1e-8) * (1 + factor);
        lambda_lb = lambda_target + 1e-8;

        // Booleans to store how phase 1 ends
        bool target_found = false;      // Target was found
        bool target_sandwiched = false; // Values above and below target found

        // Counter for the number of iterations
        int iter = 0;

        while (iter < max_iter_phase_1 && lambda < 1e30) {
            // Minimize the loss
            static_cast<void>(variables.minimize(constants, lambda, -1.0, false));
            phase_1_instances_solved++;

            if (verbose > 0) {
                Rcpp::Rcout << "    lambda = " << lambda;
                Rcpp::Rcout << " | number of clusters: " << variables.num_clusters();
                Rcpp::Rcout << '\n';
            }

            // Check each case
            if (variables.num_clusters() > current_target) {
                // Store result as a warm start for the next minimization
                variables_lb = variables;
                lambda_lb = lambda;

                // Increase lambda
                lambda *= 1 + factor;
            } else if (variables.num_clusters() == current_target) {
                // Store solution for which target was attained and keep the
                // corresponding lambda as the upper bound for this number of
                // clusters
                variables_target = variables;
                lambda_target = lambda;
                lambda_ub = lambda;

                // Store that the target was found and break the while loop
                target_found = true;
                break;
            } else {
                // Store upper bound for lambda
                lambda_ub = lambda;

                // Store that the target was sandwiched and break the loop
                target_sandwiched = true;
                break;
            }

            // Increment the counter for the number of phase 1 iterations
            iter++;
        }

        // If the target was found or sandwiched, refine lambda. In case the
        // target was found, perform fewer refinement iterations
        if (target_found || target_sandwiched) {
            if (verbose > 0) {
                Rcpp::Rcout << "Phase 2: refining lambda\n";
            }

            iter = target_found * max_iter_phase_2 / 2;

            while (iter < max_iter_phase_2 && lambda_ub - lambda_lb > 1e-6) {
                // New guess for lambda
                lambda = 0.5 * (lambda_lb + lambda_ub);

                // Minimize the loss
                static_cast<void>(variables.minimize(constants, lambda, -1.0, false));
                phase_2_instances_solved++;

                if (verbose > 0) {
                    Rcpp::Rcout << "    lambda = " << lambda;
                    Rcpp::Rcout << " | number of clusters: " << variables.num_clusters();
                    Rcpp::Rcout << '\n';
                }

                if (variables.num_clusters() > current_target) {
                    // Store result as a warm start for the next minimization
                    // and set new lower bound for lambda
                    variables_lb = variables;
                    lambda_lb = lambda;
                } else if (variables.num_clusters() == current_target) {
                    // Store solution for which target was attained and keep
                    // the corresponding lambda as the upper bound for this
                    // number of clusters
                    variables_target = variables;
                    lambda_target = lambda;
                    lambda_ub = lambda;

                    // Store that the target was found
                    target_found = true;

                    // Reset variables to warm start
                    variables = variables_lb;
                } else {
                    // Set new upper bound for lambda
                    lambda_ub = lambda;

                    // Reset variables to warm start
                    variables = variables_lb;
                }

                // Increment the counter for the number of phase 2 iterations
                iter++;
            }

            if (target_found) {
                // Add the result
                results.add_results(variables_target, lambda_target);

                // Increment the counter for the number of targets found
                targets_found++;
            } else {
                // Start the next search from the lower bound of this search
                variables_target = variables_lb;
                lambda_target = lambda_lb;
            }
        } else {
            break;
        }

        current_target--;
    }

    // Do some cleaning up on the variables
    results.finalize();

    // Return result as a list with all relevant variables
    Rcpp::List res = Rcpp::List::create(
        Rcpp::Named("clusterpath") = results.clusterpath,
        Rcpp::Named("merge") = results.merge,
        Rcpp::Named("height") = results.height,
        Rcpp::Named("info_i") = results.info_i,
        Rcpp::Named("info_d") = results.info_d,
        Rcpp::Named("phase_1_instances") = phase_1_instances_solved,
        Rcpp::Named("phase_2_instances") = phase_2_instances_solved,
        Rcpp::Named("targets_found") = targets_found
    );

    return res;
}
