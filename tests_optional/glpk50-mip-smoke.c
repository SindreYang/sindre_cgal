/* GLPK 5.0 静态连接与整数最优解的独立验收。 */
#include <glpk.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#if GLP_MAJOR_VERSION != 5 || GLP_MINOR_VERSION != 0
#error Expected GNU GLPK 5.0 headers
#endif

int main(void)
{
    glp_prob *p;
    glp_smcp lp;
    glp_iocp mip;
    int row[2] = {0, 1}, col[2] = {0, 1};
    double values[2] = {0.0, 1.0};
    double lp_obj, integer_obj;
    int rc = 0;

    if (strcmp(glp_version(), "5.0") != 0) return 1;
    p = glp_create_prob();
    if (!p) return 2;
    glp_set_obj_dir(p, GLP_MAX);
    glp_add_rows(p, 1);
    glp_set_row_bnds(p, 1, GLP_UP, 0.0, 1.5);
    glp_add_cols(p, 1);
    glp_set_col_bnds(p, 1, GLP_DB, 0.0, 2.0);
    glp_set_col_kind(p, 1, GLP_IV);
    glp_set_obj_coef(p, 1, 1.0);
    glp_load_matrix(p, 1, row, col, values);

    glp_init_smcp(&lp);
    lp.msg_lev = GLP_MSG_OFF;
    if (glp_simplex(p, &lp) != 0 || glp_get_status(p) != GLP_OPT) { rc = 3; goto done; }
    lp_obj = glp_get_obj_val(p);
    glp_init_iocp(&mip);
    mip.msg_lev = GLP_MSG_OFF;
    if (glp_intopt(p, &mip) != 0 || glp_mip_status(p) != GLP_OPT) { rc = 4; goto done; }
    integer_obj = glp_mip_obj_val(p);
    if (fabs(lp_obj - 1.5) > 1e-10 || fabs(integer_obj - 1.0) > 1e-10) { rc = 5; goto done; }
    printf("GLPK %s: LP %.1f, optimal MIP %.1f\n", glp_version(), lp_obj, integer_obj);

done:
    glp_delete_prob(p);
    glp_free_env();
    return rc;
}
