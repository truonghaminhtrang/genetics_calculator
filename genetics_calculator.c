#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct // storing the ratios of each possible genotype
{
    int A[3];
    int B[3];
} ratio;

ratio ratios;

char genotype[3][3][5] = {
    {"AABB", "AABb", "AAbb"}, {"AaBB", "AaBb", "Aabb"}, {"aaBB", "aaBb", "aabb"}};
char phenotype[3][3][30];

#define input_number 9 // number of commands

void calculate_ratio(char *a, char *b, int result[3]);
void phenotypes(int i, int j, char *A_dom, char *A_rec, char *B_dom, char *B_rec);

int main(int argc, char *argv[])
{
    // checking for input validity
    if (argc != input_number)
    {
        printf("Invalid input\n");
        return 1;
    }

    for (int i = 1; i < input_number; i++)
    {
        for (int j = 0; argv[i][j] != '\0'; j++)
        {
            if (!isalpha(argv[i][j]))
            {
                printf("Invalid input\n");
                return 1;
            }
        }
    }

    // take in gene info from user
    char *A_parent1 = argv[1];
    char *B_parent1 = argv[2];
    char *A_parent2 = argv[3];
    char *B_parent2 = argv[4];

    char *A_dominant = argv[5];
    char *A_recessive = argv[6];
    char *B_dominant = argv[7];
    char *B_recessive = argv[8];

    calculate_ratio(A_parent1, A_parent2, ratios.A);
    calculate_ratio(B_parent1, B_parent2, ratios.B);

    int count = 0; // to count the total of available genotypes later in loop
    int final_ratio = 0;

    for (int i = 0; i < 3; i++) // COUNTING THE OVERALL TOTAL COMBINATIONS
    {
        for (int j = 0; j < 3; j++)
        {
            final_ratio = ratios.A[i] * ratios.B[j];
            if (final_ratio == 0)
            {
                continue; // if any genes are non-existent, carry on to the next
            }
            count += final_ratio;
        }
    }

    int when_to_have_colon = 0; // used to know when to print ": "
    for (int i = 0; i < 3; i++) // PRINTING GENOTYPES RESULTS
    {
        for (int j = 0; j < 3; j++)
        {
            final_ratio = ratios.A[i] * ratios.B[j];
            if (final_ratio == 0)
            {
                continue;
            }

            if (when_to_have_colon != 0)
            {
                printf(" : ");
            }
            when_to_have_colon = 1;

            // printing fraction into a string
            char fraction_ratio[6];
            sprintf(fraction_ratio, "%d/%d", final_ratio, count);

            // print the final genotype ratio result
            printf("%s %s", fraction_ratio, genotype[i][j]);
        }
    }

    printf("\n");

    char unique_phenotype[9][30]; // storing only unique phenotypes
    int phenotype_count[9]; // storing the count for each phenotype (after adding in the duplicates)
    int number_of_unique_phenotypes = 0; // total number of phenotypes rn
    for (int i = 0; i < 3; i++)          // PRINTING PHENOTYPES RESULTS
    {
        for (int j = 0; j < 3; j++)
        {
            final_ratio = ratios.A[i] * ratios.B[j];
            if (final_ratio == 0)
            {
                continue;
            }

            // deciding on the current phenotype combination
            phenotypes(i, j, A_dominant, A_recessive, B_dominant, B_recessive);

            int existing_index = -1; // currently there are no duplicates

            for (int k = 0; k < number_of_unique_phenotypes; k++) // checking if the current pheno
                                                                  // is a duplicate
            {
                if (strcmp(unique_phenotype[k], phenotype[i][j]) == 0)
                {
                    existing_index = k;
                }
            }

            if (existing_index != -1) // if it is a duplicate,
                                      // add that duplicate into existing unique phenotype count
            {
                phenotype_count[existing_index] += final_ratio;
            }
            else // if it wasnt, then set up the current phenotype as a unique phenotype
            {
                strcpy(unique_phenotype[number_of_unique_phenotypes], phenotype[i][j]);
                phenotype_count[number_of_unique_phenotypes] = final_ratio;
                number_of_unique_phenotypes++;
            }
        }
    }

    // printf the final result phenotypes
    for (int k = 0; k < number_of_unique_phenotypes; k++)
    {
        if (k > 0)
        {
            printf(": ");
        }
        printf("%d/%d %s ", phenotype_count[k], count, unique_phenotype[k]);
    }
    printf("\n");
}

void calculate_ratio(char *a, char *b, int result[3]) // calculate genotype ratio for each gene
{
    for (int i = 0; i < 3; i++)
    {
        result[i] = 0;
    }

    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
        {
            char allele_parent1 = a[i];
            char allele_parent2 = b[j];

            if (isupper(allele_parent1) && isupper(allele_parent2))
            {
                result[0]++;
            }

            else if (islower(allele_parent1) && islower(allele_parent2))
            {
                result[2]++;
            }

            else
            {
                result[1]++;
            }
        }
    }

    // if there's only one genotype, then convert count from 4 to 1
    for (int i = 0; i < 3; i++)
    {
        if (result[i] == 4)
        {
            result[i] = 1;
        }
    }

    // if there is a 2:2 ratio, convert it back to 1:1 for simplicity
    for (int i = 0; i < 2; i++)
    {
        if (result[i] == 2 && result[i] / result[i + 1] == 1)
        {
            result[i] = 1;
            result[i + 1] = 1;
        }
    }

    if (result[2] == 2 && result[0] == 2)
    {
        result[2] = 1;
        result[0] = 1;
    }
}

void phenotypes(int i, int j, char *A_dom, char *A_rec, char *B_dom, char *B_rec) // find phenotype
{
    if (strchr(genotype[i][j], 'A') != NULL && strchr(genotype[i][j], 'B') != NULL)
    {
        sprintf(phenotype[i][j], "%s %s", A_dom, B_dom);
    }

    else if (strchr(genotype[i][j], 'A') != NULL && !strchr(genotype[i][j], 'B'))
    {
        sprintf(phenotype[i][j], "%s %s", A_dom, B_rec);
    }

    else if (!strchr(genotype[i][j], 'A') && strchr(genotype[i][j], 'B') != NULL)
    {
        sprintf(phenotype[i][j], "%s %s", A_rec, B_dom);
    }

    else
    {
        sprintf(phenotype[i][j], "%s %s", A_rec, B_rec);
    }
}
