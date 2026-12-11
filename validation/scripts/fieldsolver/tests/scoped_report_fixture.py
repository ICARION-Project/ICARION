# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""Synthetic reporting-only evidence; never scientific acceptance evidence."""
import hashlib
import json


def make_reference(root):
    def write(path, value):
        path.write_text(json.dumps(value))
        return hashlib.sha256(path.read_bytes()).hexdigest()
    binary=root/'fake-executable';binary.write_bytes(b'unit-test bytes; not executable')
    source=dict(base_tree='synthetic-only',diagnostic_tree='synthetic-only',
                executable_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),inputs={},runner_code={})
    fine='se_0p0078125ns';recommended='me_4ns_c512'
    def summary(ids, first):
        groups={};attempts=[]
        for i,key in enumerate(ids,first):
            directory=root/key;directory.mkdir()
            config={'simulation':{'rng_seed':i}}
            h=write(directory/'input.json',config)
            receipt=dict(returncode=0,status='EXITED',input_sha256=h,executable_sha256=source['executable_sha256'])
            rh=write(directory/'receipt.json',receipt)
            observation=dict(job_id=key,ions=[dict(ion_id=0,collision_seed=i)])
            write(directory/'observables.json',observation)
            groups[key]=dict(complete=True,completed_blocks=1,expected_blocks=1,states={key:'COMPLETE'},
                observations=[observation],metrics={'median_arrival_s':{'estimate':1e-4},
                'active_fraction':{'simultaneous_interval':[0.,.01]}})
            attempts.append(dict(job_id=key,path=str(directory/'receipt.json'),receipt_sha256=rh))
        return dict(status='PASS',complete_for_stage=True,defects=[],calibration_states={'fixture':'COMPLETE'},
                    groups=groups,attempt_history=attempts,source_identity=source,readiness={'precision_ready':True},
                    scientific_sha256='synthetic-science',evidence_sha256='synthetic-evidence',reference_analysis_sha256='synthetic-ref')
    se=summary(['se_0p03125ns','se_0p015625ns',fine],1)
    me=summary([recommended],10)
    me['readiness']['reference_anchor']={'id':fine}
    me['comparisons']=[dict(a=recommended,b='independent_reference:'+fine,
                           metrics={'median_arrival_s':{'interval':[-1e-7,1e-7]}})]
    se_path=root/'se.json';me_path=root/'me.json';se_h=write(se_path,se);me_h=write(me_path,me)
    sr=dict(status='PASS',summary_sha256=se_h,median_refinements=[dict(a='se_0p015625ns',b=fine,
        inside=True,preserved_margin_s=2e-6,interval_s=[-1e-7,1e-7])])
    mr=dict(status='PASS',summary_sha256=me_h,source_identity=source,independent_comparisons={
        recommended:{'median_arrival_s':{'interval':[-1e-7,1e-7]},'mean_K_eV':{
        'interval':[-.001023069727162932,-.00011499223888241863],
        'difference':-.0005690309830226753,'relative_difference':-.012139878500079379}}})
    sr_path=root/'sr.json';mr_path=root/'mr.json';sr_h=write(sr_path,sr);write(mr_path,mr)
    settings=root/'settings.json';write(settings,dict(executable=str(binary),studies={'drift':{
        'recommended_multi_config':recommended,'median_relative_margin':.02,'loss_absolute_margin':.05}}))
    auth=root/'auth.json';write(auth,dict(approved=True,reviewer='synthetic test only',
        analysis_sha256=se['reference_analysis_sha256'],review_result_sha256=sr_h,
        reference_evidence_sha256=se['evidence_sha256'],scientific_sha256=se['scientific_sha256']))
    history=root/'history.json';write(history,dict(status='FAIL',convergence_gate={'status':'PARTIAL'},
                                              inputs={'convergence_reference_dt':1e-9}))
    files=dict(se_summary=se_path,me_summary=me_path,se_review=sr_path,me_review=mr_path,
               settings=settings,reference_authorization=auth,historical_1ns=history)
    manifest=root/'references.json';write(manifest,dict(schema_version=1,scope='SYNTHETIC_UNIT_TEST_ONLY',
        files={k:dict(path=str(v),sha256=hashlib.sha256(v.read_bytes()).hexdigest()) for k,v in files.items()}))
    return manifest
