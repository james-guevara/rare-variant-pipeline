"""Vectorized frequency counts with the shared VCF policy and receipts.

Autosomes and X/Y both count every selected sample with numpy. The X/Y path applies
carrier_frequencies.expected_ploidy/count_call exactly (same reason precedence), so
values, per-record audits and receipts equal the scalar FrequencyCounter's.
"""
from collections import Counter
import numpy as np
from carrier_frequencies import FrequencyCounter, SETS, REASONS, SEX_REASONS, frequency_region, expected_ploidy

CODES = REASONS + SEX_REASONS
CODE = {reason: i for i, reason in enumerate(CODES)}
REGIONS = {'X': ('X_PAR', 'X_nonPAR'), 'Y': ('Y_nonPAR',)}


class ZarrFrequencyCounter(FrequencyCounter):
    def __init__(self,metadata,chromosome,samples,sex_policy=None):
        super().__init__(metadata,chromosome,sex_policy)
        lookup={s:i for i,s in enumerate(samples)}
        self.sample_lookup=lookup
        self.indexes={group:np.asarray([lookup[s] for s,u,_ in self.samples if group=='cohort' or u],dtype=np.int64) for group in SETS}
        if self.sex_chromosome:
            # Per-sample plan for each region, in self.samples (cohort) order:
            # expected ploidy (0 when excluded) and the exclusion reason code (-1 when counted).
            self.unrelated_mask=np.asarray([u for _,u,_ in self.samples],dtype=bool)
            self.plans={}
            for region in REGIONS[self.chromosome]:
                plan=[expected_ploidy(region,sex) for _,_,sex in self.samples]
                self.plans[region]=(np.asarray([p or 0 for p,_ in plan],dtype=np.int8),
                                    np.asarray([CODE[e] if e else -1 for _,e in plan],dtype=np.int16))

    def _sex_calls(self,record,region):
        """Per cohort sample: reason code, AC, AN under expected_ploidy + count_call."""
        ploidy,excluded=self.plans[region]
        index=self.indexes['cohort']
        gt=record.gt[index];raw=record.source_gt[index]
        length=np.sum(gt!=-2,axis=1)            # GT tuple length (padding is trailing)
        called=np.sum(gt>=0,axis=1)             # non-None alleles
        alt=np.sum(gt==1,axis=1)
        invalid=np.any((gt< -2)|(gt>1),axis=1)  # allele outside (None, 0, 1)
        # A multiallelic heterozygote remains invalid in a haploid region, even when
        # both alleles are non-target ALTs projecting to 0/0 (GT forced to (0,1)).
        forced=np.all(raw>=0,axis=1)&np.any(raw!=raw[:,:1],axis=1)
        C=CODE
        diploid=np.select(
            [length==0,invalid,length!=2,called==0,called==1],
            [C['excluded_missing'],C['excluded_invalid_allele'],C['excluded_unexpected_ploidy'],C['excluded_missing'],C['counted_diploid_partial']],
            C['counted_diploid_complete'])
        haploid=np.select(
            [forced,length==0,invalid,(length!=1)&(length!=2),called==0,called<length,(length==2)&(alt==1)],
            [C['excluded_haploid_heterozygous'],C['excluded_missing'],C['excluded_invalid_allele'],C['excluded_unexpected_ploidy'],
             C['excluded_missing'],C['excluded_haploid_partial'],C['excluded_haploid_heterozygous']],
            np.where(length==1,C['counted_haploid'],C['counted_diploid_encoded_haploid']))
        reason=np.where(excluded>=0,excluded,np.where(ploidy==2,diploid,np.where(ploidy==1,haploid,C['excluded_unknown_ploidy'])))
        counted_diploid=(reason==C['counted_diploid_complete'])|(reason==C['counted_diploid_partial'])
        counted_haploid=(reason==C['counted_haploid'])|(reason==C['counted_diploid_encoded_haploid'])
        ac=np.where(counted_diploid,alt,np.where(counted_haploid,(alt>0).astype(alt.dtype),0))
        an=np.where(counted_diploid,called,np.where(counted_haploid,1,0))
        return reason.astype(np.int64),ac,an

    def _count_sex(self,record,allele_class):
        region=frequency_region(self.chromosome,record.pos)
        reason,ac,an=self._sex_calls(record,region)
        result={};audit={}
        for group in SETS:
            mask=slice(None) if group=='cohort' else self.unrelated_mask
            r,a,n=reason[mask],ac[mask],an[mask]
            counts=np.bincount(r,minlength=len(CODES))
            reasons=Counter({CODES[i]:int(k) for i,k in enumerate(counts) if k})
            value=dict(ac=int(a.sum()),an=int(n.sum()),counted_genotypes=int(np.sum(n>0)),reference_genotypes=int(np.sum((n>0)&(a==0))))
            value['af']=value['ac']/value['an'] if value['an'] else None
            value['excluded_genotypes']=self.sizes[group]-value['counted_genotypes']
            result.update({group+'_'+k:v for k,v in value.items()})
            assert sum(reasons.values())==self.sizes[group]
            audit[group]=reasons
            for k,v in reasons.items():self.audit[allele_class,group,k]+=v
            self.zero_an[allele_class,group]+=value['an']==0
        self.matched[allele_class]+=1
        result['frequency_region']=region
        self.regions[allele_class,region]+=1
        return result,audit

    def count(self,record,allele_class):
        if self.sex_chromosome:
            return self._count_sex(record,allele_class)
        result={};audit={}
        for group in SETS:
            gt=record.gt[self.indexes[group]]
            length=np.sum(gt!=-2,axis=1)
            invalid=np.any((gt < -2)|(gt > 1),axis=1)
            called=np.sum(gt>=0,axis=1)
            complete=(~invalid)&(length==2)&(called==2)
            partial=(~invalid)&(length==2)&(called==1)
            eligible=complete|partial
            acs=np.sum(gt==1,axis=1)*eligible
            ans=called*eligible
            reasons=Counter()
            reasons['excluded_missing']=int(np.sum((length==0)|((~invalid)&(length==2)&(called==0))))
            reasons['excluded_invalid_allele']=int(np.sum(invalid & (length>0)))
            reasons['excluded_unexpected_ploidy']=int(np.sum((~invalid)&(length!=2)&(length>0)))
            reasons['counted_diploid_complete']=int(np.sum(complete))
            reasons['counted_diploid_partial']=int(np.sum(partial))
            reasons=Counter({k:v for k,v in reasons.items() if v})
            ac=int(acs.sum());an=int(ans.sum());counted=int(eligible.sum())
            value=dict(ac=ac,an=an,af=ac/an if an else None,counted_genotypes=counted,
                       reference_genotypes=int(np.sum(eligible & (acs==0))),excluded_genotypes=self.sizes[group]-counted)
            assert sum(reasons.values())==self.sizes[group]
            result.update({group+'_'+k:v for k,v in value.items()});audit[group]=reasons
            for reason,n in reasons.items():self.audit[allele_class,group,reason]+=n
            self.zero_an[allele_class,group]+=an==0
        self.matched[allele_class]+=1
        return result,audit
