#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { PSITE_BACKEND_TEST } from './tests/psite_backend/main'

workflow {
    PSITE_BACKEND_TEST()
}
