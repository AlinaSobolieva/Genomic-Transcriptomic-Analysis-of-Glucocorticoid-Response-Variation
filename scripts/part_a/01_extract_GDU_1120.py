# -*- coding: utf-8 -*-
"""GDU 97: extract a frozen literature panel of 1120 rsIDs from local VCF.gz.

Requires Python 3 standard library only. Does not modify the input VCF.
This is a pre-QC, rsID-column-only extraction, NOT final GRCh38 harmonization.
"""
import csv
import gzip
import json
import re
import sys
from collections import Counter
from pathlib import Path

CANDIDATES = set("""rs4103
rs5475
rs7356
rs9384
rs13090
rs15921
rs26427
rs31287
rs36622
rs37035
rs42931
rs80400
rs91710
rs131429
rs131430
rs154244
rs158391
rs166211
rs166995
rs171803
rs175119
rs187178
rs187612
rs190683
rs200891
rs202029
rs213637
rs216873
rs220788
rs221795
rs222852
rs227649
rs227880
rs229571
rs231478
rs236450
rs239934
rs247791
rs248101
rs248643
rs250145
rs250430
rs251855
rs286223
rs289710
rs300035
rs313624
rs317856
rs325828
rs339729
rs355689
rs375017
rs397605
rs417557
rs425181
rs425422
rs444297
rs454282
rs492799
rs504793
rs514495
rs522909
rs524908
rs525403
rs526045
rs529822
rs531815
rs538645
rs584803
rs611108
rs613214
rs621932
rs624420
rs633683
rs639459
rs643608
rs651279
rs651987
rs654128
rs656104
rs661552
rs665049
rs681811
rs684632
rs689459
rs690418
rs698915
rs708770
rs717450
rs724208
rs731440
rs734570
rs734679
rs736020
rs737204
rs738443
rs743479
rs745749
rs749174
rs749326
rs754000
rs757352
rs760657
rs761924
rs766910
rs768394
rs785475
rs799457
rs807267
rs809972
rs816212
rs843631
rs844833
rs847100
rs852089
rs854795
rs873458
rs877836
rs880043
rs880659
rs880674
rs885950
rs886441
rs887993
rs888675
rs893845
rs896136
rs898820
rs899198
rs900531
rs910593
rs911817
rs914314
rs917585
rs919781
rs926113
rs933305
rs941449
rs941926
rs955915
rs969775
rs994038
rs1001073
rs1007096
rs1007122
rs1020081
rs1020120
rs1022549
rs1041898
rs1050863
rs1051009
rs1054132
rs1058502
rs1076149
rs1108000
rs1110258
rs1131820
rs1151127
rs1153122
rs1153948
rs1155715
rs1164856
rs1164857
rs1164858
rs1205171
rs1218598
rs1228529
rs1234219
rs1240649
rs1265758
rs1275396
rs1276462
rs1280984
rs1291100
rs1317577
rs1320483
rs1342275
rs1352312
rs1368442
rs1371385
rs1376896
rs1379868
rs1396097
rs1401138
rs1408069
rs1408858
rs1410575
rs1419936
rs1423738
rs1444043
rs1468273
rs1476110
rs1492103
rs1498056
rs1517922
rs1521345
rs1525063
rs1529505
rs1532445
rs1539330
rs1559155
rs1562782
rs1564485
rs1610037
rs1646067
rs1647990
rs1648142
rs1667599
rs1675090
rs1676486
rs1682337
rs1697139
rs1809794
rs1810187
rs1845543
rs1859441
rs1873625
rs1879037
rs1893233
rs1978487
rs1981294
rs1985358
rs1988017
rs1988499
rs1995162
rs2027237
rs2039588
rs2049490
rs2050288
rs2051541
rs2057819
rs2069910
rs2072016
rs2072443
rs2074451
rs2078203
rs2083867
rs2138132
rs2161343
rs2178779
rs2209313
rs2229129
rs2232950
rs2233252
rs2234768
rs2235788
rs2236647
rs2237250
rs2239726
rs2240516
rs2246012
rs2253693
rs2254248
rs2254448
rs2259657
rs2267591
rs2269799
rs2277628
rs2280397
rs2280516
rs2282444
rs2284350
rs2295281
rs2296887
rs2300697
rs2302118
rs2305160
rs2317323
rs2329844
rs2335407
rs2340756
rs2344116
rs2348570
rs2359795
rs2363536
rs2371129
rs2380435
rs2381163
rs2385067
rs2387976
rs2388881
rs2395891
rs2399594
rs2410822
rs2418485
rs2420147
rs2422008
rs2429744
rs2460432
rs2471628
rs2472680
rs2473263
rs2476920
rs2485262
rs2490696
rs2501872
rs2512149
rs2517202
rs2522420
rs2524379
rs2567342
rs2568032
rs2586431
rs2618985
rs2622893
rs2648545
rs2659107
rs2672027
rs2679232
rs2699869
rs2712353
rs2723152
rs2729835
rs2730355
rs2732160
rs2733537
rs2747421
rs2749883
rs2776932
rs2779180
rs2795005
rs2802248
rs2812500
rs2828337
rs2834267
rs2834655
rs2838734
rs2839148
rs2839220
rs2848122
rs2856728
rs2867932
rs2876048
rs2876698
rs2914441
rs2915640
rs2938387
rs2956993
rs2960846
rs2982380
rs2984920
rs2993664
rs3003556
rs3015983
rs3026411
rs3027160
rs3093044
rs3095751
rs3114863
rs3212208
rs3735326
rs3737134
rs3743951
rs3745640
rs3755883
rs3758587
rs3760352
rs3760659
rs3761821
rs3763787
rs3766746
rs3770683
rs3771863
rs3772054
rs3784752
rs3793243
rs3795140
rs3802984
rs3803683
rs3807572
rs3812577
rs3816689
rs3825073
rs3826440
rs3845436
rs3846921
rs3853657
rs3865451
rs3886043
rs3903273
rs3912395
rs3931940
rs3934834
rs3949817
rs4044528
rs4072226
rs4075428
rs4075678
rs4077128
rs4092590
rs4105702
rs4147779
rs4242902
rs4253082
rs4280240
rs4294047
rs4309551
rs4334003
rs4341789
rs4408545
rs4419797
rs4419802
rs4429966
rs4433629
rs4442022
rs4442562
rs4452682
rs4561044
rs4577265
rs4610125
rs4626616
rs4633327
rs4645932
rs4653108
rs4671960
rs4671961
rs4675246
rs4681888
rs4688030
rs4700774
rs4703157
rs4704147
rs4719278
rs4726100
rs4728142
rs4735336
rs4735337
rs4754857
rs4761800
rs4762514
rs4766688
rs4767092
rs4768048
rs4777959
rs4791618
rs4795402
rs4802112
rs4802210
rs4807507
rs4810572
rs4823270
rs4843073
rs4843074
rs4843075
rs4845142
rs4845143
rs4845391
rs4845671
rs4845965
rs4852222
rs4874158
rs4877920
rs4886723
rs4887017
rs4889991
rs4902574
rs4902681
rs4904441
rs4911432
rs4915463
rs4917760
rs4923905
rs4924398
rs4924543
rs4924696
rs4930013
rs4951232
rs4968392
rs4975257
rs4976450
rs4982740
rs4985671
rs4985752
rs4990638
rs5007143
rs5027651
rs5748426
rs5752890
rs5756520
rs5763241
rs5763939
rs5994328
rs5998168
rs5999861
rs6001666
rs6001675
rs6031114
rs6034532
rs6070101
rs6070412
rs6081215
rs6095748
rs6096822
rs6112023
rs6433294
rs6439982
rs6445662
rs6464104
rs6482235
rs6489794
rs6493387
rs6495717
rs6499102
rs6504745
rs6509542
rs6510696
rs6512244
rs6531673
rs6537874
rs6541250
rs6543137
rs6543190
rs6543688
rs6545924
rs6565112
rs6581076
rs6602982
rs6605324
rs6607302
rs6651024
rs6678163
rs6680053
rs6698147
rs6700436
rs6701440
rs6707038
rs6709463
rs6739040
rs6749185
rs6751431
rs6787500
rs6794101
rs6842678
rs6867913
rs6870205
rs6899939
rs6904470
rs6969676
rs6974327
rs6992113
rs7020664
rs7027886
rs7029757
rs7031135
rs7044556
rs7068248
rs7071536
rs7072702
rs7089504
rs7099954
rs7104239
rs7112160
rs7114842
rs7121523
rs7123112
rs7162168
rs7173954
rs7178423
rs7194275
rs7198922
rs7201472
rs7202124
rs7208469
rs7211204
rs7212615
rs7215059
rs7215091
rs7252014
rs7252443
rs7254268
rs7256770
rs7260546
rs7287018
rs7303131
rs7307358
rs7309495
rs7310071
rs7349097
rs7406439
rs7531095
rs7535818
rs7535902
rs7544118
rs7554577
rs7556661
rs7557784
rs7583293
rs7607369
rs7617523
rs7622109
rs7655786
rs7662660
rs7673908
rs7674549
rs7678870
rs7734906
rs7755418
rs7776488
rs7796045
rs7800004
rs7800379
rs7814786
rs7826635
rs7828555
rs7846830
rs7870685
rs7897947
rs7909628
rs7910759
rs7912054
rs7915524
rs7937766
rs7955208
rs7969455
rs8007588
rs8015121
rs8015364
rs8019318
rs8019656
rs8031878
rs8033385
rs8041381
rs8046065
rs8047140
rs8079226
rs8082593
rs8084522
rs8093033
rs8100003
rs8104044
rs8106239
rs8107155
rs8138714
rs8141719
rs8181837
rs8192846
rs9268671
rs9268926
rs9320357
rs9320936
rs9327831
rs9329125
rs9345007
rs9356424
rs9374081
rs9391941
rs9394332
rs9394849
rs9418982
rs9425483
rs9459964
rs9503168
rs9503750
rs9525211
rs9526443
rs9550639
rs9568307
rs9577208
rs9608854
rs9612575
rs9614143
rs9621042
rs9623522
rs9669529
rs9804001
rs9816697
rs9818999
rs9837294
rs9843470
rs9844028
rs9873175
rs9898989
rs9931197
rs9932977
rs9939124
rs9944058
rs9976377
rs9981167
rs9994839
rs10002500
rs10018581
rs10039049
rs10040993
rs10053292
rs10056610
rs10085780
rs10099060
rs10122618
rs10135174
rs10150986
rs10175156
rs10175994
rs10180924
rs10234768
rs10247327
rs10254007
rs10270975
rs10278839
rs10283808
rs10417905
rs10419980
rs10426094
rs10439560
rs10445262
rs10485504
rs10487531
rs10489832
rs10492239
rs10505733
rs10513437
rs10746914
rs10753733
rs10759742
rs10781518
rs10784359
rs10786211
rs10789169
rs10790231
rs10793870
rs10802903
rs10803657
rs10814016
rs10816772
rs10816808
rs10816809
rs10825754
rs10830625
rs10835861
rs10843879
rs10848917
rs10851425
rs10858304
rs10861465
rs10865479
rs10866831
rs10872060
rs10880357
rs10881678
rs10885031
rs10887780
rs10890795
rs10897251
rs10902646
rs10906402
rs10908294
rs10908509
rs10910393
rs10915569
rs10917502
rs10920617
rs10931765
rs10937705
rs10939637
rs10942766
rs10948030
rs10971930
rs10985118
rs10986186
rs10998256
rs11019504
rs11024428
rs11033637
rs11037685
rs11055463
rs11055552
rs11064391
rs11069200
rs11076685
rs11077851
rs11078050
rs11078514
rs11078835
rs11079013
rs11080090
rs11083620
rs11121515
rs11122486
rs11123840
rs11176799
rs11181644
rs11187149
rs11191835
rs11210029
rs11215427
rs11223771
rs11227152
rs11227523
rs11231168
rs11238359
rs11243539
rs11246074
rs11249756
rs11254935
rs11260629
rs11264449
rs11465897
rs11583322
rs11595182
rs11599950
rs11602147
rs11612965
rs11633087
rs11638679
rs11644259
rs11645488
rs11653940
rs11662992
rs11667775
rs11672145
rs11684782
rs11686934
rs11700925
rs11701068
rs11707455
rs11731421
rs11743893
rs11750868
rs11760186
rs11760934
rs11764123
rs11771456
rs11780582
rs11781057
rs11789719
rs11812459
rs11859842
rs11864893
rs11931349
rs11972565
rs12001816
rs12023358
rs12026410
rs12037440
rs12038736
rs12046117
rs12051425
rs12061304
rs12066850
rs12067652
rs12104320
rs12128782
rs12143597
rs12170546
rs12191676
rs12198274
rs12206258
rs12216600
rs12223081
rs12226809
rs12229919
rs12232182
rs12310416
rs12335026
rs12372446
rs12376091
rs12417156
rs12420866
rs12423255
rs12432242
rs12433896
rs12438495
rs12440899
rs12441390
rs12443981
rs12452935
rs12469151
rs12473017
rs12495371
rs12497322
rs12528442
rs12532512
rs12538049
rs12544414
rs12548608
rs12568353
rs12588013
rs12590875
rs12597503
rs12601422
rs12608593
rs12609941
rs12611262
rs12615702
rs12620091
rs12628373
rs12663563
rs12705071
rs12712550
rs12714300
rs12754385
rs12764555
rs12766521
rs12782356
rs12801370
rs12853479
rs12869031
rs12886153
rs12886225
rs12889492
rs12891572
rs12896659
rs12937670
rs12943647
rs12946082
rs12972505
rs12981801
rs12984389
rs13022989
rs13045764
rs13074297
rs13110591
rs13146124
rs13208583
rs13227095
rs13251987
rs13254911
rs13285411
rs13288811
rs13296597
rs13330019
rs13332660
rs13345379
rs13375820
rs13383433
rs13409819
rs13438039
rs16833391
rs16858988
rs16968876
rs16982927
rs17005151
rs17031905
rs17034661
rs17049688
rs17072872
rs17094235
rs17108932
rs17173596
rs17178720
rs17208551
rs17221848
rs17239727
rs17280306
rs17294949
rs17304079
rs17340646
rs17488036
rs17586305
rs17654580
rs17689830
rs17752165
rs17817433
rs17834472
rs17849707
rs28366567
rs28405309
rs28483034
rs28625750
rs28661936
rs28696285
rs28716093
rs28727501
rs34052614
rs34095805
rs34110357
rs34178679
rs34207686
rs34271500
rs34593176
rs34601615
rs34764163
rs34771359
rs34798965
rs35208348
rs35288741
rs35329388
rs35337224
rs35340483
rs35406858
rs35633888
rs35852153
rs35928809
rs36045169
rs36074193
rs36126214
rs41305955
rs55678304
rs55703208
rs55736017
rs55757919
rs55776343
rs55858345
rs55919522
rs56029302
rs56054674
rs56114983
rs56151717
rs56210829
rs56253436
rs56280739
rs56292278
rs56321786
rs56360702
rs57057834
rs57207815
rs57599040
rs57707013
rs57988909
rs58563808
rs58702553
rs59234427
rs59464952
rs59484405
rs59562633
rs59955497
rs59972631
rs60003963
rs60061787
rs60157471
rs60363452
rs60376483
rs60492890
rs60522104
rs60526571
rs60549974
rs60764301
rs60949757
rs61281171
rs61805806
rs61830924
rs61937390
rs61940015
rs62186968
rs62262832
rs62286957
rs62485930
rs66958482
rs67587726
rs67847575
rs68085001
rs71636250
rs72621417
rs72655777
rs72727827
rs72775869
rs72796240
rs72841889
rs72847865
rs72927001
rs72955322
rs73014059
rs73186506
rs73207638
rs73276063
rs73590564
rs74088731
rs74120548
rs74483671
rs74491182
rs74790820
rs75437513
rs75451648
rs75554353
rs75646569
rs75860520
rs76030742
rs76319841
rs76538121
rs76725778
rs76999064
rs77182671
rs77930358
rs78018877
rs78038088
rs78234594
rs78347813
rs78389896
rs78859681
rs78884002
rs78963632
rs78995522
rs79136516
rs79317105
rs79456037
rs80131903
rs80187089
rs111232287
rs111489119
rs111701937
rs111955762
rs112352153
rs113042532
rs113406520
rs113525110
rs113594194
rs114006309
rs114051245
rs114297956
rs116562404
rs116946336
rs117014649
rs118007260
rs140357742
rs140550412
rs141572139
rs142121408
rs142390960
rs146897569
rs147516307
rs147602401
rs148147174
rs148279123
rs149480527
rs181026405
rs182463723
rs185018498
rs186486051
rs188482382
rs189248268
rs190301164""".split())
assert len(CANDIDATES) == 1120, "Candidate panel unexpectedly altered"
CANDIDATES_B = {x.encode('ascii') for x in CANDIDATES}
RS_RE = re.compile(rb'(?<![A-Za-z0-9_])rs[0-9]+(?![A-Za-z0-9_])')
EXPECTED_IDS = {f'EG6000{i:02d}' for i in range(1, 99) if i != 58}
VCF_NAME = 'Ukraine_bgi_all_ann_GWAS_Clinvar.vcf.gz'


def allele_summary(row, n_samples):
    """Unfiltered, record-local AC/AN; exclude any sample with partial GT."""
    format_tags = row[8].split(':')
    if 'GT' not in format_tags:
        return {'GT_present': False, 'called_samples': 0, 'AN': 0, 'AC_per_ALT': '',
                'AF_per_ALT': '', 'call_rate': 0.0}
    gt_index = format_tags.index('GT')
    counts = Counter()
    called = an = 0
    n_alt = len(row[4].split(','))
    for sample in row[9:]:
        components = sample.split(':')
        if gt_index >= len(components):
            continue
        alleles = re.split(r'[|/]', components[gt_index])
        if not alleles or any(not a.isdigit() for a in alleles):
            continue
        allele_ids = [int(a) for a in alleles]
        if any(a > n_alt for a in allele_ids):
            continue
        called += 1
        an += len(allele_ids)
        counts.update(allele_ids)
    acs = [counts[k] for k in range(1, n_alt + 1)]
    return {'GT_present': True, 'called_samples': called, 'AN': an,
            'AC_per_ALT': ','.join(str(x) for x in acs),
            'AF_per_ALT': ','.join(f'{x/an:.8f}' for x in acs) if an else '',
            'call_rate': round(called/n_samples, 6) if n_samples else 0.0}


def run():
    script_dir = Path(__file__).resolve().parent
    if len(sys.argv)>2:
        raise SystemExit('Usage: py -3 extract_GDU_1120.py [path_to_input.vcf.gz]')
    input_vcf = Path(sys.argv[1]) if len(sys.argv)==2 else script_dir / VCF_NAME
    if not input_vcf.is_file():
        raise SystemExit(f'ERROR: GDU VCF not found: {input_vcf}\n'
                         'Copy this .py file next to the big .vcf.gz or pass the full path in quotes.')
    if input_vcf.stat().st_size < 100:
        raise SystemExit('ERROR: input VCF appears empty. STOP.')
    with input_vcf.open('rb') as f:
        if f.read(2) != b'\x1f\x8b':
            raise SystemExit('ERROR: file is not gzip-compressed, or incomplete.')
    outdir = script_dir / 'GDU_1120_RESULTS'
    outdir.mkdir(exist_ok=True)
    output_vcf = outdir / 'GDU_candidate_records_by_rsID_preQC.vcf.gz'
    output_tsv = outdir / 'GDU_candidate_hits_preQC.tsv'
    tmp_vcf = outdir / 'GDU_candidate_records_by_rsID_preQC.vcf.gz.partial'
    tmp_tsv = outdir / 'GDU_candidate_hits_preQC.tsv.partial'
    columns = ['rsID', 'CHROM', 'POS', 'VCF_ID', 'REF', 'ALT', 'QUAL', 'FILTER',
               'GT_in_FORMAT', 'raw_called_samples', 'raw_AN', 'raw_AC_per_ALT',
               'raw_AF_per_ALT', 'raw_call_rate', 'qc_status', 'GRCh38_harmonization']
    n_records = n_hits = n_with_rs = n_missing_gt = 0
    matched = Counter()
    samples = []
    chrom1_lengths = set()
    ref_lines = []
    header_found = False
    try:
        with gzip.open(input_vcf, 'rb') as reader, \
                gzip.open(tmp_vcf, 'wb', compresslevel=5) as selected, \
                tmp_tsv.open('w', newline='', encoding='utf-8') as tsv:
            writer = csv.DictWriter(tsv, delimiter='\t', fieldnames=columns)
            writer.writeheader()
            for raw in reader:
                if raw.startswith(b'#'):
                    selected.write(raw)
                    if raw.startswith(b'##reference='):
                        ref_lines.append(raw.decode('utf-8', 'replace').strip())
                    if raw.startswith(b'##contig=<ID=1,') or raw.startswith(b'##contig=<ID=chr1,'):
                        match = re.search(rb'length=([0-9]+)', raw)
                        if match:
                            chrom1_lengths.add(int(match.group(1)))
                    if raw.startswith(b'#CHROM\t'):
                        names = raw.rstrip(b'\r\n').decode('utf-8', 'replace').split('\t')
                        if len(names)<10 or names[8]!='FORMAT':
                            raise ValueError('VCF lacks FORMAT/sample genotype columns')
                        samples = names[9:]
                        if len(samples)!=97 or set(samples)!=EXPECTED_IDS or len(set(samples))!=97:
                            raise ValueError(f'Sample check failed: {len(samples)} IDs; expected exact GDU97 set')
                        header_found = True
                        print('GDU samples verified: 97 IDs. Reading compressed VCF...', flush=True)
                    continue
                if not header_found:
                    raise ValueError('No #CHROM header before data')
                n_records += 1
                if n_records % 1_000_000 == 0:
                    print(f'Read {n_records:,} records; selected {n_hits:,} records', flush=True)
                early = raw.split(b'\t', 4)
                if len(early)<4:
                    continue
                raw_id = early[2]
                if b'rs' not in raw_id:
                    continue
                id_rs = set(RS_RE.findall(raw_id))
                if id_rs:
                    n_with_rs += 1
                hits = id_rs & CANDIDATES_B
                if not hits:
                    continue
                parts = raw.rstrip(b'\r\n').decode('utf-8', 'replace').split('\t')
                if len(parts) != 106:
                    raise ValueError(f'Unexpected number of genotype columns: {len(parts)} at {parts[:2]}')
                info = allele_summary(parts, 97)
                if not info['GT_present']:
                    n_missing_gt += 1
                selected.write(raw)
                n_hits += 1
                for rid in sorted(hits):
                    sid = rid.decode('ascii')
                    matched[sid] += 1
                    writer.writerow({'rsID': sid, 'CHROM':parts[0], 'POS':parts[1],
                        'VCF_ID':parts[2], 'REF':parts[3], 'ALT':parts[4],
                        'QUAL':parts[5], 'FILTER':parts[6],
                        'GT_in_FORMAT':str(info['GT_present']),
                        'raw_called_samples':info['called_samples'],
                        'raw_AN':info['AN'], 'raw_AC_per_ALT':info['AC_per_ALT'],
                        'raw_AF_per_ALT':info['AF_per_ALT'],
                        'raw_call_rate':info['call_rate'],
                        'qc_status':'NOT_PERFORMED', 'GRCh38_harmonization':'PENDING'})
        tmp_vcf.replace(output_vcf)
        tmp_tsv.replace(output_tsv)
    except Exception:
        for tmp in [tmp_vcf, tmp_tsv]:
            if tmp.exists():
                tmp.unlink()
        raise
    absent = sorted(CANDIDATES-set(matched), key=lambda x:int(x[2:]))
    with (outdir/'GDU_rsIDs_not_matched_by_VCF_ID.tsv').open('w', encoding='utf-8', newline='') as f:
        f.write('rsID\treason\n')
        for sid in absent:
            f.write(f'{sid}\tNOT_IN_VCF_ID_NEEDS_COORDINATE_ALLELE_CHECK\n')
    summary = {'input_file_name':input_vcf.name, 'input_size_bytes':input_vcf.stat().st_size,
       'whole_gzip_stream_read_successfully':True, 'samples_in_GDU_VCF':len(samples),
       'GDU_sample_IDs_match_expected':True, 'primary_literature_candidates':len(CANDIDATES),
       'variant_records_scanned':n_records, 'variant_records_with_rsID_in_ID':n_with_rs,
       'candidate_variant_records_selected':n_hits,
       'unique_candidate_rsIDs_matched':len(matched),
       'candidate_rsIDs_not_matched_in_ID':len(absent),
       'rsIDs_with_multiple_records':{r:n for r,n in matched.items() if n>1},
       'selected_records_without_GT':n_missing_gt,
       'reference_header':ref_lines, 'chr1_contig_length_if_given':sorted(chrom1_lengths),
       'GRCh38_alelle_harmonization':'NOT_VERIFIED', 'genotype_QC':'NOT_PERFORMED',
       'IMPORTANT':'Only rsIDs in VCF ID were matched. Missing rsID != absent variant or AF=0. Raw AC/AN unfiltered; do not use for final population estimates.'}
    (outdir/'GDU_extraction_summary.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print('\n===== COMPLETE =====')
    for key in ('variant_records_scanned','candidate_variant_records_selected',
                'unique_candidate_rsIDs_matched','candidate_rsIDs_not_matched_in_ID',
                'selected_records_without_GT'):
        print(f'{key}: {summary[key]}')
    print('Outputs in:', outdir)
    print('Send GDU_extraction_summary.json and GDU_candidate_hits_preQC.tsv.')
    print('Keep the small VCF locally for coordinate/allele matching and later QC.')

if __name__=='__main__':
    try:
        run()
    except (OSError, ValueError, EOFError, gzip.BadGzipFile) as e:
        raise SystemExit(f'ERROR: {e}')
