"""Honor the enforced trial envelope or install explicit standalone caps."""
import os
import resource


def apply_limits(cpu_seconds, address_space_bytes):
    cpu_seconds, address_space_bytes = int(cpu_seconds), int(address_space_bytes)
    if min(cpu_seconds, address_space_bytes) <= 0:
        raise ValueError('Resource limits must be positive')
    if os.environ.get('QUANTUM_TRIAL_ENVELOPE') == '1':
        cpu = resource.getrlimit(resource.RLIMIT_CPU)
        memory = resource.getrlimit(resource.RLIMIT_AS)
        cores = sorted(os.sched_getaffinity(0))
        if any(value == resource.RLIM_INFINITY or value <= 0 for value in (*cpu, *memory)):
            raise RuntimeError('The trial marker requires finite positive inherited hard and soft limits')
        if not 1 <= len(cores) <= 4:
            raise RuntimeError('The inherited trial envelope is incomplete')
        return {'mode': 'inherited-enforced-trial', 'CPU_soft_seconds': cpu[0],
            'CPU_hard_seconds': cpu[1], 'address_space_soft_bytes': memory[0],
            'address_space_hard_bytes': memory[1], 'affinity_cores': cores,
            'standalone_requested_CPU_seconds': cpu_seconds,
            'standalone_requested_address_space_bytes': address_space_bytes,
            'resource_limits_changed': False}
    resource.setrlimit(resource.RLIMIT_CPU, (cpu_seconds, cpu_seconds + 1))
    resource.setrlimit(resource.RLIMIT_AS, (address_space_bytes, address_space_bytes))
    return {'mode': 'standalone', 'CPU_soft_seconds': cpu_seconds,
        'CPU_hard_seconds': cpu_seconds + 1, 'address_space_soft_bytes': address_space_bytes,
        'address_space_hard_bytes': address_space_bytes, 'resource_limits_changed': True}
